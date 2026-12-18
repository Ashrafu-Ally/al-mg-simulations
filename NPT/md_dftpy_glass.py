#!/usr/bin/env python
"""
md_dftpy_glass.py -- orbital-free-DFT (DFTpy) molecular dynamics of an Al-Mg melt quench,
driven through ASE (Langevin thermostat), followed by RDF analysis of glass formation.

Protocol (per composition, ~1000 atoms, composition given in WEIGHT-% Al):
    melt   : T_HI (1500 K) for N_MELT steps
    quench : linear T_HI -> T_LO over N_QUENCH steps
    hold   : T_LO for N_HOLD steps
  Volume is PRESCRIBED (isotropic cell scaling from VF_MELT x ambient volume at T_HI to
  VF_FINAL x ambient volume at T_LO).  It is a stand-in for NPT, not a true barostat.

Usage:  python md_dftpy_glass.py --wt-al 50 --tag Al50Mg50 --mode serial [--smoke]
        srun -n 32 python md_dftpy_glass.py --wt-al 50 --tag Al50Mg50 --mode mpi
Every setting can be overridden with an environment variable (see ENV below).
Re-running the same command resumes from the last checkpoint.
"""
import argparse
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import glass_protocol as gp
import rdf_tools as rt

from ase import Atoms, units
from ase.io import write
from ase.md.langevin import Langevin
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary
from ase.parallel import world


def env(name, default, cast=float):
    v = os.environ.get(name)
    return cast(v) if v not in (None, "") else default


def say(msg, fh=None):
    if world.rank == 0:
        line = "[%s] %s" % (time.strftime("%Y-%m-%d %H:%M:%S"), msg)
        print(line, flush=True)
        if fh is not None:
            fh.write(line + "\n"); fh.flush()


# ----------------------------------------------------------------------------
def make_calculator(a, species):
    """DFTpy calculator.  Keys that your installed DFTpy version does not have are
    reported (not silently ignored) so API differences show up in the log."""
    from dftpy.config import DefaultOption, OptionFormat
    from dftpy.api.api4ase import DFTpyCalculator

    cfg = DefaultOption()

    def setopt(sec, key, val):
        if sec != "PP" and (sec not in cfg or key not in cfg[sec]):
            say("WARNING: DFTpy config has no [%s] %s -- option ignored (check your DFTpy version)"
                % (sec, key))
        cfg.setdefault(sec, {})[key] = val

    pp_dir = os.path.abspath(a.pp_dir)
    setopt("PATH", "pppath", pp_dir)
    for el, fn in (("Al", a.pp_al), ("Mg", a.pp_mg)):
        if el in species:
            if not os.path.isfile(os.path.join(pp_dir, fn)):
                raise FileNotFoundError("pseudopotential %s not found in %s (see README, section 3)"
                                        % (fn, pp_dir))
            setopt("PP", el, fn)
    setopt("JOB", "calctype", "Energy Force Stress" if a.log_stress else "Energy Force")
    setopt("EXC", "xc", "LDA")
    setopt("KEDF", "kedf", a.kedf)
    setopt("GRID", "gap", a.gap)
    setopt("OPT", "method", a.opt_method)
    if a.opt_maxiter > 0:
        setopt("OPT", "maxiter", a.opt_maxiter)
    cfg = OptionFormat(cfg)
    return DFTpyCalculator(config=cfg)


def make_langevin(atoms, dt, T, friction, seed):
    rng = np.random.default_rng(seed)
    try:
        return Langevin(atoms, timestep=dt, temperature_K=T, friction=friction, rng=rng,
                        logfile=None)
    except TypeError:  # older ASE
        return Langevin(atoms, dt, temperature=T * units.kB, friction=friction,
                        rng=np.random.RandomState(seed), logfile=None)


def set_T(dyn, T):
    try:
        dyn.set_temperature(temperature_K=T)
    except TypeError:
        dyn.set_temperature(T * units.kB)


def bcast_flag(flag):
    buf = np.array([1 if flag else 0], dtype=np.int32)
    world.broadcast(buf, 0)
    return bool(buf[0])


# ----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("--wt-al", type=float, required=True, help="weight-%% Al (rest Mg)")
    ap.add_argument("--tag", required=True)
    ap.add_argument("--mode", choices=["serial", "mpi"], default="serial")
    ap.add_argument("--smoke", action="store_true", help="tiny 5x5x5 cell, a few steps (plumbing test)")
    ap.add_argument("--outroot", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "runs"))
    ap.add_argument("--pp-dir", default=env("PP_DIR", os.path.join(os.path.dirname(os.path.abspath(__file__)), "pp"), str))
    ap.add_argument("--pp-al", default=env("PP_AL", "al.lda.recpot", str))
    ap.add_argument("--pp-mg", default=env("PP_MG", "mg.lda.recpot", str))
    ap.add_argument("--kedf", default=env("KEDF", "WT", str))
    ap.add_argument("--gap", type=float, default=env("GAP", 0.25))
    ap.add_argument("--opt-method", default=env("OPT_METHOD", "TN", str))
    ap.add_argument("--opt-maxiter", type=int, default=env("OPT_MAXITER", 0, int))
    ap.add_argument("--log-stress", action="store_true", default=bool(env("LOG_STRESS", 0, int)))
    ap.add_argument("--n-side", type=int, default=env("N_SIDE", 10, int))
    ap.add_argument("--n-melt", type=int, default=env("N_MELT", 1500, int))
    ap.add_argument("--n-quench", type=int, default=env("N_QUENCH", 3000, int))
    ap.add_argument("--n-hold", type=int, default=env("N_HOLD", 500, int))
    ap.add_argument("--dt-fs", type=float, default=env("DT_FS", 2.0))
    ap.add_argument("--t-hi", type=float, default=env("T_HI", 1500.0))
    ap.add_argument("--t-lo", type=float, default=env("T_LO", 300.0))
    ap.add_argument("--vf-melt", type=float, default=env("VF_MELT", 1.18))
    ap.add_argument("--vf-final", type=float, default=env("VF_FINAL", 1.03))
    ap.add_argument("--friction", type=float, default=env("FRICTION", 0.01), help="Langevin, 1/fs")
    ap.add_argument("--chunk", type=int, default=env("CHUNK", 10, int))
    ap.add_argument("--traj-every", type=int, default=env("TRAJ_EVERY", 50, int))
    ap.add_argument("--autofit", type=int, default=env("AUTO_FIT", 1, int),
                    help="1: after a few steps, rescale melt:quench:hold to fill WALL_HOURS")
    ap.add_argument("--wall-hours", type=float, default=env("WALL_HOURS", 47.5))
    ap.add_argument("--seed", type=int, default=env("SEED", 12345, int))
    a = ap.parse_args()

    if a.smoke:
        a.n_side, a.n_melt, a.n_quench, a.n_hold = 5, 4, 6, 4
        a.chunk, a.traj_every, a.autofit = 1, 1, 0
        a.tag += "_SMOKE"
    a.chunk = max(1, a.chunk)
    a.traj_every = max(a.chunk, (a.traj_every // a.chunk) * a.chunk)

    clock = gp.WallClock(a.wall_hours)
    out = os.path.join(a.outroot, "%s_%s" % (a.tag, a.mode))
    if world.rank == 0:
        os.makedirs(out, exist_ok=True)
    world.barrier()
    log = open(os.path.join(out, "md.log"), "a") if world.rank == 0 else None
    say("=== %s  mode=%s  MPI ranks seen by ASE: %d ===" % (a.tag, a.mode, world.size), log)
    if a.mode == "mpi" and world.size == 1:
        say("WARNING: --mode mpi but only 1 MPI rank is running (use srun / mpirun)", log)

    # ---- initial state or restart ------------------------------------------
    rpath = os.path.join(out, "restart.npz")
    symbols, pos, L0, L_init = gp.build_initial(a.wt_al, a.n_side, a.vf_melt, a.seed)
    sched = gp.Schedule(a.n_melt, a.n_quench, a.n_hold, a.t_hi, a.t_lo, a.vf_melt, a.vf_final, L0)
    step, vel, resumed = 0, None, False
    if os.path.isfile(rpath):
        st = gp.load_restart(rpath)
        symbols, pos, vel, step = st["symbols"], st["positions"], st["velocities"], st["step"]
        sched.n_melt, sched.n_quench, sched.n_hold = st["n_melt"], st["n_quench"], st["n_hold"]
        resumed = True
        say("RESUMING from step %d of %d" % (step, sched.total), log)
    n_al, n_mg = symbols.count("Al"), symbols.count("Mg")
    say("atoms=%d (Al %d, Mg %d)  wt%%Al requested=%.2f  actual=%.2f"
        % (len(symbols), n_al, n_mg, a.wt_al,
           100 * n_al * gp.MASS["Al"] / (n_al * gp.MASS["Al"] + n_mg * gp.MASS["Mg"])), log)

    atoms = Atoms(symbols=symbols, positions=pos, cell=[sched.length(step)] * 3, pbc=True)
    atoms.calc = make_calculator(a, set(symbols))
    if vel is None:
        MaxwellBoltzmannDistribution(atoms, temperature_K=a.t_hi, rng=np.random.default_rng(a.seed))
        Stationary(atoms)
    else:
        atoms.set_velocities(vel)
    dt = a.dt_fs * units.fs
    dyn = make_langevin(atoms, dt, sched.temperature(step), a.friction / units.fs, a.seed + step)

    def meta_dump(extra=None):
        if world.rank == 0:
            m = dict(vars(a)); m.update(sched.as_dict()); m["n_atoms"] = len(symbols)
            m["n_Al"], m["n_Mg"] = n_al, n_mg
            m["cooling_rate_K_per_s"] = (a.t_hi - a.t_lo) / (sched.n_quench * a.dt_fs * 1e-15)
            if extra: m.update(extra)
            json.dump(m, open(os.path.join(out, "run_meta.json"), "w"), indent=2)
    meta_dump()

    # ---- MD loop --------------------------------------------------------------
    chunk_times, last_t, finished = [], 0.0, False
    say("steps total=%d (melt %d, quench %d, hold %d), dt=%.1f fs, quench rate=%.2e K/s"
        % (sched.total, sched.n_melt, sched.n_quench, sched.n_hold, a.dt_fs,
           (a.t_hi - a.t_lo) / (sched.n_quench * a.dt_fs * 1e-15)), log)
    say("step stage T_target T_inst Epot(eV) Etot(eV) boxL(A) s/step" + (" P(GPa)" if a.log_stress else ""), log)
    while step < sched.total:
        n = min(a.chunk, sched.total - step)
        mid = step + 0.5 * n
        T, Lnew = sched.temperature(mid), sched.length(mid)
        Lold = float(atoms.cell[0, 0])
        if abs(Lnew - Lold) > 1e-9:
            atoms.set_cell([Lnew] * 3, scale_atoms=True)
        set_T(dyn, T)
        t0 = time.time()
        dyn.run(n)
        last_t = time.time() - t0
        step += n
        chunk_times.append(last_t)

        line = "%d %s %.0f %.0f %.4f %.4f %.4f %.2f" % (
            step, sched.stage(step - 1), T, atoms.get_temperature(), atoms.get_potential_energy(),
            atoms.get_potential_energy() + atoms.get_kinetic_energy(), Lnew, last_t / n)
        if a.log_stress:
            try:
                line += " %.3f" % (-np.mean(atoms.get_stress()[:3]) / units.GPa)
            except Exception as e:  # stress is optional
                line += " nan"
        say(line, log)

        if world.rank == 0:
            if step % a.traj_every == 0 or step == sched.total:
                atoms.info.update(step=step, stage=sched.stage(step - 1), T_target=float(T))
                write(os.path.join(out, "traj.extxyz"), atoms, format="extxyz", append=True)
            gp.save_restart(rpath, step, atoms.get_positions(), atoms.get_velocities(), symbols, sched)

        # one-time calibration: rescale the protocol to the 48 h budget
        if a.autofit and not resumed and step == 4 * a.chunk:
            s_step = float(np.median(chunk_times[1:])) / a.chunk
            afford = int(0.85 * clock.remaining_for_md() / max(s_step, 1e-6))
            new_total = max(10 * step, min(afford + step, 200000))
            buf = np.array([new_total], dtype=np.int64); world.broadcast(buf, 0); new_total = int(buf[0])
            sched.rescale(new_total)
            say("AUTO_FIT: %.1f s/step -> protocol rescaled to %d steps (melt %d, quench %d, hold %d); "
                "quench rate %.2e K/s" % (s_step, sched.total, sched.n_melt, sched.n_quench, sched.n_hold,
                                          (a.t_hi - a.t_lo) / (sched.n_quench * a.dt_fs * 1e-15)), log)
            meta_dump(dict(autofit_s_per_step=s_step))
            if world.rank == 0:
                gp.save_restart(rpath, step, atoms.get_positions(), atoms.get_velocities(), symbols, sched)

        if bcast_flag(world.rank == 0 and clock.must_stop(last_t)):
            say("WALL-CLOCK LIMIT reached at step %d of %d: checkpoint saved, stopping MD. "
                "Re-submit the same script to continue." % (step, sched.total), log)
            break
    else:
        finished = True
        say("MD finished all %d steps." % sched.total, log)

    # ---- RDF analysis ----------------------------------------------------------
    if world.rank == 0:
        meta_dump(dict(finished=finished, steps_done=step))
        try:
            summ = rt.analyze_run(out)
            for k in ("melt", "final"):
                if summ and k in summ:
                    say("RDF %-5s T=%.0fK  R_WA=%s  split2nd=%s  -> %s" % (
                        k, summ[k]["T_target"],
                        "%.2f" % summ[k]["metrics"]["R_WA"] if summ[k]["metrics"] else "n/a",
                        summ[k]["metrics"]["second_peak_split"] if summ[k]["metrics"] else "n/a",
                        summ[k]["verdict"]), log)
            if not finished:
                say("NOTE: run not finished -- 'final' RDF is from the last stage reached.", log)
        except Exception as e:
            say("RDF analysis failed (%r). Run later:  python rdf_tools.py %s" % (e, out), log)
        log.close()
    world.barrier()


if __name__ == "__main__":
    main()
