"""Heat/hold/cool NPT protocol for pure Al (~10,000 atoms).

Protocol (after Wang et al., J. Phys. Chem. B 2020, adapted for Al):
  1. Hold at 300 K (initial equilibration).
  2. Heat 300 -> 3000 K.
  3. Hold at 3000 K for 30 ps.
  4. Cool 3000 -> 300 K at a controlled rate (K/s), default 1e12 K/s.

Checkpointing is time-based (every CHECKPOINT_INTERVAL steps), not just
at phase boundaries, since each phase can be tens of thousands of steps.

Usage:
    python npt_heat_hold_cool_Al.py                     # fresh run, 1e12 K/s
    python npt_heat_hold_cool_Al.py --cooling_rate 1e13
    python npt_heat_hold_cool_Al.py --restart
"""

import os
import sys
import pickle
import argparse
import numpy as np

from ase.build import bulk
try:
    from ase.md.melchionna import MelchionnaNPT as NPT
except ImportError:
    from ase.md.npt import NPT
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution
from ase.geometry import cellpar_to_cell
from ase.io.trajectory import Trajectory
from ase import units

from dftpy.config import DefaultOption, OptionFormat, PrintConf
from dftpy.api.api4ase import DFTpyCalculator

np.random.seed(6666)

ELEMENT = "Al"
A_LATTICE = 4.05
BULK_MODULUS_GPA = 76.0
PP_FILE = "Al_lda.oe01.recpot"
PP_DIR = "pp"

SIZE = 22   # 22^3 = 10648 atoms (fcc primitive cell, 1 atom/cell)

DT_FS = 1.0            # matches paper's 1 fs timestep
T_START = 300.0
T_MELT = 3000.0
INIT_HOLD_PS = 5.0
HEAT_TIME_PS = 30.0    # assumption: paper gives no heating rate
MELT_HOLD_PS = 30.0    # from paper
DEFAULT_COOLING_RATE = 1.0e13   # K/s - paper's FASTEST rate (range: 1e11-1e13).
# NOTE: paper's rates are calibrated for classical EAM/LAMMPS, where millions
# of steps are cheap. With OFDFT at ~10k atoms, 1e13 K/s alone means ~270,000
# cooling steps; 1e12 means ~2.7M; 1e11 means ~27M. Pilot a short run first
# to measure seconds/step before committing to the full schedule.

LOG_INTERVAL = 10
CHECKPOINT_INTERVAL = 1000   # steps between checkpoints (multiple of LOG_INTERVAL)

TTIME_FS = 20.0
PTIME_FS = 75.0
EXTERNAL_STRESS_GPA = 0.0

CHECKPOINT_FILE = "Al_glass_checkpoint.pkl"
PROGRESS_FILE = "Al_glass_progress.txt"


def build_atoms():
    atoms = bulk(ELEMENT, crystalstructure="fcc", a=A_LATTICE)
    atoms = atoms * (SIZE, SIZE, SIZE)
    atoms.set_cell(cellpar_to_cell(atoms.cell.cellpar()), scale_atoms=True)
    return atoms


def build_calculator():
    conf = DefaultOption()
    conf["PATH"]["pppath"] = PP_DIR
    conf["PP"][ELEMENT] = PP_FILE
    conf["OPT"]["method"] = "TN"
    conf["KEDF"]["kedf"] = "WT"
    conf["JOB"]["calctype"] = "Energy Force Stress"
    conf["OUTPUT"]["time"] = False
    conf = OptionFormat(conf)
    PrintConf(conf)
    return DFTpyCalculator(config=conf)


def build_phases(cooling_rate_K_per_s, dt_fs, log_interval):
    def ps_to_steps(ps):
        steps = round(ps * 1000.0 / dt_fs)
        return max(log_interval, (steps // log_interval) * log_interval)

    cool_time_s = (T_MELT - T_START) / cooling_rate_K_per_s
    cool_time_ps = cool_time_s * 1e12

    phases = [
        {"name": "init_hold", "T_start": T_START, "T_end": T_START,
         "steps": ps_to_steps(INIT_HOLD_PS), "traj": "Al_init_hold.traj"},
        {"name": "heat", "T_start": T_START, "T_end": T_MELT,
         "steps": ps_to_steps(HEAT_TIME_PS), "traj": "Al_heat.traj"},
        {"name": "melt_hold", "T_start": T_MELT, "T_end": T_MELT,
         "steps": ps_to_steps(MELT_HOLD_PS), "traj": "Al_melt_hold.traj"},
        {"name": "cool", "T_start": T_MELT, "T_end": T_START,
         "steps": ps_to_steps(cool_time_ps), "traj": "Al_cool.traj"},
    ]
    return phases


def save_checkpoint(atoms, phase_idx, step_in_phase, dyn):
    calc = atoms.calc
    atoms.calc = None
    state = {
        "atoms": atoms,
        "phase_idx": phase_idx,
        "step_in_phase": step_in_phase,
        "eta": getattr(dyn, "eta", None),
        "zeta": getattr(dyn, "zeta", None),
        "zeta_integrated": getattr(dyn, "zeta_integrated", None),
    }
    with open(CHECKPOINT_FILE, "wb") as f:
        pickle.dump(state, f)
    atoms.calc = calc

    with open(PROGRESS_FILE, "w") as f:
        f.write(f"{phase_idx},{step_in_phase}\n")
    print(f"[checkpoint] phase={phase_idx} step_in_phase={step_in_phase}", flush=True)


def load_checkpoint():
    with open(CHECKPOINT_FILE, "rb") as f:
        return pickle.load(f)


def run_phase(atoms, dyn, phase_idx, phase, resume_steps, log_interval,
              checkpoint_interval):
    remaining = phase["steps"] - resume_steps
    if remaining <= 0:
        return

    traj = Trajectory(phase["traj"], "a", atoms)
    step_counter = [resume_steps]

    def printenergy(a=atoms):
        epot = a.get_potential_energy() / len(a)
        ekin = a.get_kinetic_energy() / len(a)
        current_temp = ekin / (1.5 * units.kB)
        volume = a.get_volume()
        print("[{}] Step={:<8d} Epot={:.5f} Ekin={:.5f} T={:.3f} "
              "Etot={:.5f} Vol={:.3f}".format(
                  phase["name"], step_counter[0], epot, ekin, current_temp,
                  epot + ekin, volume), flush=True)
        step_counter[0] += log_interval

    def check_stop():
        if os.path.isfile("dftpy_stopfile"):
            print("Stopfile detected. Exiting gracefully.")
            sys.exit(0)

    def do_checkpoint():
        save_checkpoint(atoms, phase_idx, step_counter[0], dyn)

    n_before = len(dyn.observers)
    dyn.attach(check_stop, interval=log_interval)
    dyn.attach(printenergy, interval=log_interval)
    dyn.attach(traj.write, interval=log_interval)
    dyn.attach(do_checkpoint, interval=checkpoint_interval)

    if phase["T_start"] == phase["T_end"]:
        dyn.set_temperature(temperature_K=float(phase["T_end"]))
        dyn.run(remaining)
    else:
        total_chunks = phase["steps"] // log_interval
        start_chunk = resume_steps // log_interval
        n_chunks = remaining // log_interval
        for i in range(n_chunks):
            chunk_idx = start_chunk + i + 1
            T_now = phase["T_start"] + (phase["T_end"] - phase["T_start"]) * (
                chunk_idx / total_chunks)
            dyn.set_temperature(temperature_K=float(T_now))
            dyn.run(log_interval)

    del dyn.observers[n_before:]
    traj.close()
    save_checkpoint(atoms, phase_idx, phase["steps"], dyn)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cooling_rate", type=float, default=DEFAULT_COOLING_RATE,
                         help="Cooling rate in K/s (paper range: 1e11-1e13)")
    parser.add_argument("--restart", action="store_true")
    parser.add_argument("--pilot_steps", type=int, default=None,
                         help="Override init_hold steps with a small number "
                              "to time a quick pilot run, e.g. --pilot_steps 200")
    args = parser.parse_args()

    dt = DT_FS * units.fs
    phases = build_phases(args.cooling_rate, DT_FS, LOG_INTERVAL)
    if args.pilot_steps is not None:
        phases = [phases[0]]
        phases[0]["steps"] = max(LOG_INTERVAL, args.pilot_steps)
        print(f"[pilot] running only {phases[0]['steps']} steps to time performance",
              flush=True)

    total_steps = sum(p["steps"] for p in phases)
    print(f"[schedule] cooling_rate={args.cooling_rate:.2e} K/s, "
          f"{len(phases)} phases, total steps={total_steps} "
          f"({total_steps * DT_FS / 1000:.3f} ps)", flush=True)
    for p in phases:
        print(f"  - {p['name']}: {p['T_start']:.0f}->{p['T_end']:.0f} K, "
              f"{p['steps']} steps ({p['steps'] * DT_FS / 1000:.3f} ps)", flush=True)

    B = BULK_MODULUS_GPA * units.GPa
    ttime = TTIME_FS * units.fs
    ptime = PTIME_FS * units.fs
    pfactor = ptime ** 2 * B
    externalstress = EXTERNAL_STRESS_GPA * units.GPa

    start_phase_idx = 0
    start_resume_steps = 0

    if args.restart and os.path.isfile(CHECKPOINT_FILE) and os.path.isfile(PROGRESS_FILE):
        state = load_checkpoint()
        atoms = state["atoms"]
        start_phase_idx = state["phase_idx"]
        start_resume_steps = state["step_in_phase"]

        atoms.calc = build_calculator()

        phase = phases[start_phase_idx]
        if phase["T_start"] == phase["T_end"]:
            T_now = phase["T_end"]
        else:
            frac = start_resume_steps / phase["steps"]
            T_now = phase["T_start"] + (phase["T_end"] - phase["T_start"]) * frac

        dyn = NPT(atoms, timestep=dt, temperature_K=T_now,
                  externalstress=externalstress, ttime=ttime, pfactor=pfactor)

        if state.get("eta") is not None:
            dyn.eta = state["eta"]
        if state.get("zeta") is not None:
            dyn.zeta = state["zeta"]
        if state.get("zeta_integrated") is not None:
            dyn.zeta_integrated = state["zeta_integrated"]

        if start_resume_steps >= phase["steps"]:
            start_phase_idx += 1
            start_resume_steps = 0

        print(f"[restart] resuming phase={start_phase_idx} "
              f"step_in_phase={start_resume_steps}", flush=True)
    else:
        atoms = build_atoms()
        atoms.calc = build_calculator()
        MaxwellBoltzmannDistribution(atoms, temperature_K=T_START)
        dyn = NPT(atoms, timestep=dt, temperature_K=T_START,
                  externalstress=externalstress, ttime=ttime, pfactor=pfactor)
        print(f"[start] fresh run, {len(atoms)} atoms", flush=True)

    for idx in range(start_phase_idx, len(phases)):
        resume = start_resume_steps if idx == start_phase_idx else 0
        run_phase(atoms, dyn, idx, phases[idx], resume, LOG_INTERVAL,
                  CHECKPOINT_INTERVAL)

    print("All phases complete.", flush=True)


if __name__ == "__main__":
    main()
