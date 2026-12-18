"""Continuous slow-melting NPT simulation (Al or Mg)."""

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

TEMPS = [300, 500, 700, 900, 1200, 1700, 2000]   # K, ascending

DT_FS = 2.0
TOTAL_STEPS = 5000    # 5000 * 2 fs = 10 ps total run
LOG_INTERVAL = 10

ELEMENT_PARAMS = {
    "Mg": dict(crystalstructure="hcp", a=3.21, c=5.21, bulk_modulus_GPa=36.0,
               pp="Mg_lda.oe01.recpot"),
    "Al": dict(crystalstructure="fcc", a=4.05, bulk_modulus_GPa=76.0,
               pp="Al_lda.oe01.recpot"),
}

SIZE = 4
TTIME_FS = 20.0
PTIME_FS = 75.0
EXTERNAL_STRESS_GPA = 0.0
PP_DIR = "pp"

CHECKPOINT_FILE = None
PROGRESS_FILE = None


def build_atoms(element):
    p = ELEMENT_PARAMS[element]
    if p["crystalstructure"] == "hcp":
        atoms = bulk(element, crystalstructure="hcp", a=p["a"], c=p["c"])
    elif p["crystalstructure"] == "fcc":
        atoms = bulk(element, crystalstructure="fcc", a=p["a"])
    else:
        raise ValueError(f"Unsupported crystalstructure for {element}")
    atoms = atoms * (SIZE, SIZE, SIZE)
    atoms.set_cell(cellpar_to_cell(atoms.cell.cellpar()), scale_atoms=True)
    return atoms


def build_calculator(element):
    p = ELEMENT_PARAMS[element]
    conf = DefaultOption()
    conf["PATH"]["pppath"] = PP_DIR
    conf["PP"][element] = p["pp"]
    conf["OPT"]["method"] = "TN"
    conf["KEDF"]["kedf"] = "WT"
    conf["JOB"]["calctype"] = "Energy Force Stress"
    conf["OUTPUT"]["time"] = False
    conf = OptionFormat(conf)
    PrintConf(conf)
    return DFTpyCalculator(config=conf)


def build_stage_schedule(element, temps, total_steps, log_interval):
    # Splits total_steps evenly across all ramp+hold stages; leftover
    # steps (from rounding) go to the final hold.
    n = len(temps)
    n_segments = 2 * (n - 1) + 1

    seg_steps = (total_steps // n_segments // log_interval) * log_interval
    seg_steps = max(seg_steps, log_interval)
    leftover = total_steps - seg_steps * n_segments

    stages = []
    for i, T in enumerate(temps):
        if i > 0:
            stages.append({"type": "ramp", "T_start": temps[i - 1],
                            "T_end": T, "steps": seg_steps})
        steps = seg_steps + (leftover if i == n - 1 else 0)
        stages.append({"type": "hold", "T": T, "steps": steps,
                        "traj": f"{element}_{T}K.traj"})
    return stages


def save_checkpoint(atoms, completed_idx, dyn):
    # Calculator is not pickled (FFT/grid state isn't reliably picklable);
    # it's rebuilt with build_calculator() on restart instead.
    calc = atoms.calc
    atoms.calc = None
    state = {
        "atoms": atoms,
        "completed_idx": completed_idx,
        "eta": getattr(dyn, "eta", None),
        "zeta": getattr(dyn, "zeta", None),
        "zeta_integrated": getattr(dyn, "zeta_integrated", None),
    }
    with open(CHECKPOINT_FILE, "wb") as f:
        pickle.dump(state, f)
    atoms.calc = calc

    with open(PROGRESS_FILE, "w") as f:
        f.write(f"{completed_idx}\n")
    print(f"[checkpoint] saved after completed_idx={completed_idx}", flush=True)


def load_checkpoint():
    with open(CHECKPOINT_FILE, "rb") as f:
        return pickle.load(f)


def run_stage_hold(atoms, dyn, T_target, hold_steps, traj_name, log_interval,
                    step_offset=0):
    traj = Trajectory(traj_name, "a", atoms)
    step_counter = [step_offset]

    def printenergy(a=atoms):
        epot = a.get_potential_energy() / len(a)
        ekin = a.get_kinetic_energy() / len(a)
        current_temp = ekin / (1.5 * units.kB)
        volume = a.get_volume()
        print("[hold {:.0f}K] Step={:<8d} Epot={:.5f} Ekin={:.5f} T={:.3f} "
              "Etot={:.5f} Vol={:.3f}".format(
                  T_target, step_counter[0], epot, ekin, current_temp,
                  epot + ekin, volume), flush=True)
        step_counter[0] += log_interval

    def check_stop():
        if os.path.isfile("dftpy_stopfile"):
            print("Stopfile detected. Exiting simulation gracefully.")
            sys.exit(0)

    # Track observer-list length so we can cleanly detach only the ones
    # added here (dyn.attach() gives no removable handle).
    n_before = len(dyn.observers)
    dyn.attach(check_stop, interval=log_interval)
    dyn.attach(printenergy, interval=log_interval)
    dyn.attach(traj.write, interval=log_interval)

    dyn.run(hold_steps)

    del dyn.observers[n_before:]
    traj.close()


def run_stage_ramp(atoms, dyn, T_start, T_end, ramp_steps, log_interval):
    n_chunks = max(1, ramp_steps // log_interval)
    temps = np.linspace(T_start, T_end, n_chunks)
    for i, T_now in enumerate(temps):
        if os.path.isfile("dftpy_stopfile"):
            print("Stopfile detected during ramp. Exiting gracefully.")
            sys.exit(0)
        dyn.set_temperature(temperature_K=float(T_now))
        dyn.run(log_interval)
        epot = atoms.get_potential_energy() / len(atoms)
        ekin = atoms.get_kinetic_energy() / len(atoms)
        current_temp = ekin / (1.5 * units.kB)
        print(f"[ramp {T_start:.0f}->{T_end:.0f}K] chunk {i+1}/{n_chunks} "
              f"target={T_now:.1f}K actual={current_temp:.1f}K "
              f"Epot={epot:.5f} Ekin={ekin:.5f}", flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("element", choices=list(ELEMENT_PARAMS.keys()))
    parser.add_argument("--restart", action="store_true")
    args = parser.parse_args()
    element = args.element

    global CHECKPOINT_FILE, PROGRESS_FILE
    CHECKPOINT_FILE = f"{element}_checkpoint.pkl"
    PROGRESS_FILE = f"{element}_progress.txt"

    dt = DT_FS * units.fs
    stages = build_stage_schedule(element, TEMPS, TOTAL_STEPS, LOG_INTERVAL)

    total_check = sum(s["steps"] for s in stages)
    print(f"[schedule] {len(stages)} stages, total steps = {total_check} "
          f"({total_check * DT_FS / 1000:.3f} ps)", flush=True)

    p = ELEMENT_PARAMS[element]
    B = p["bulk_modulus_GPa"] * units.GPa
    ttime = TTIME_FS * units.fs
    ptime = PTIME_FS * units.fs
    pfactor = ptime ** 2 * B
    externalstress = EXTERNAL_STRESS_GPA * units.GPa

    completed_idx = -1

    if args.restart and os.path.isfile(CHECKPOINT_FILE) and os.path.isfile(PROGRESS_FILE):
        state = load_checkpoint()
        atoms = state["atoms"]
        completed_idx = state["completed_idx"]

        atoms.calc = build_calculator(element)

        last_stage = stages[completed_idx]
        T_for_dyn = last_stage["T"] if last_stage["type"] == "hold" else last_stage["T_end"]

        dyn = NPT(atoms, timestep=dt, temperature_K=T_for_dyn,
                  externalstress=externalstress, ttime=ttime, pfactor=pfactor)

        if state.get("eta") is not None:
            dyn.eta = state["eta"]
        if state.get("zeta") is not None:
            dyn.zeta = state["zeta"]
        if state.get("zeta_integrated") is not None:
            dyn.zeta_integrated = state["zeta_integrated"]

        print(f"[restart] resuming after stage index {completed_idx}", flush=True)
    else:
        atoms = build_atoms(element)
        atoms.calc = build_calculator(element)

        MaxwellBoltzmannDistribution(atoms, temperature_K=TEMPS[0])

        dyn = NPT(atoms, timestep=dt, temperature_K=TEMPS[0],
                  externalstress=externalstress, ttime=ttime, pfactor=pfactor)

        print("[start] fresh run", flush=True)

    for idx, stage in enumerate(stages):
        if idx <= completed_idx:
            continue
        if stage["type"] == "ramp":
            run_stage_ramp(atoms, dyn, stage["T_start"], stage["T_end"],
                            stage["steps"], LOG_INTERVAL)
        else:
            run_stage_hold(atoms, dyn, stage["T"], stage["steps"],
                            stage["traj"], LOG_INTERVAL)
        save_checkpoint(atoms, idx, dyn)

    print("All stages complete.", flush=True)


if __name__ == "__main__":
    main()
