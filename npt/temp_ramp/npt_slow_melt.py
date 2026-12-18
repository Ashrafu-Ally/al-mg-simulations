"""
Continuous slow-melting NPT simulation.

Instead of independent jobs at each temperature, this script runs ONE
continuous trajectory that:
  1. Starts at the lowest temperature (e.g. 300 K) and equilibrates (hold).
  2. Ramps linearly up to the next temperature over `RAMP_TIME_PS`.
  3. Holds (equilibrates) at that temperature over `HOLD_TIME_PS`, writing
     a dedicated .traj file for that plateau.
  4. Repeats for each successive temperature in TEMPS.

State (positions, velocities, cell) is carried forward continuously —
nothing is reset between stages, so the metal is genuinely "slowly melted"
rather than independently quenched at each T.

A checkpoint (.pkl of Atoms + a stage-progress marker file) is written
after every completed stage so the job can be resumed with `--restart`
if it times out or crashes (useful since this will run much longer than
a single stage would).

Usage:
    python npt_slow_melt.py Al --restart          # resume if checkpoint exists
    python npt_slow_melt.py Mg
"""

import os
import sys
import pickle
import argparse
import numpy as np
from ase.build import bulk
from ase.md.npt import NPT
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution
from ase.geometry import cellpar_to_cell
from ase.io.trajectory import Trajectory
from ase import units

from dftpy.config import DefaultOption, OptionFormat, PrintConf
from dftpy.api.api4ase import DFTpyCalculator

np.random.seed(6666)

# =========================== CONFIG ===========================

TEMPS = [300, 500, 700, 900, 1200, 1500, 1700, 2000]  # K, in ascending order

RAMP_TIME_PS = 5.0    # time to linearly ramp between consecutive temperatures
HOLD_TIME_PS = 10.0   # equilibration/hold time at each plateau temperature
DT_FS = 2.0           # timestep (fs)
LOG_INTERVAL = 10      # steps between trajectory writes / log lines

# Per-element physical parameters used for the barostat pfactor.
# Add more elements here if needed.
ELEMENT_PARAMS = {
    "Al": dict(crystalstructure="fcc", a=4.05, bulk_modulus_GPa=76.0,
               pp="Al_lda.oe01.recpot"),
    "Mg": dict(crystalstructure="hcp", a=3.21, c=5.21, bulk_modulus_GPa=36.0,
               pp="Mg_lda.oe01.recpot"),
}

SIZE = 4               # supercell repetition (size x size x size, or x x x for hcp)
TTIME_FS = 20.0
PTIME_FS = 75.0
EXTERNAL_STRESS_GPA = 0.0

CHECKPOINT_FILE = None  # set at runtime, e.g. "Al_checkpoint.pkl"
PROGRESS_FILE = None    # set at runtime, e.g. "Al_progress.txt"

# ================================================================


def build_atoms(element):
    p = ELEMENT_PARAMS[element]
    if p["crystalstructure"] == "hcp":
        atoms = bulk(element, crystalstructure="hcp", a=p["a"], c=p["c"])
    else:
        atoms = bulk(element, crystalstructure=p["crystalstructure"], a=p["a"])
    atoms = atoms * (SIZE, SIZE, SIZE)
    new_cell = cellpar_to_cell(atoms.cell.cellpar())
    atoms.set_cell(new_cell, scale_atoms=True)
    return atoms


def build_calculator(element):
    p = ELEMENT_PARAMS[element]
    conf = DefaultOption()
    conf["PATH"]["pppath"] = "pp"
    conf["PP"][element] = p["pp"]
    conf["OPT"]["method"] = "TN"
    conf["KEDF"]["kedf"] = "WT"
    conf["JOB"]["calctype"] = "Energy Force Stress"
    conf["OUTPUT"]["time"] = False
    conf = OptionFormat(conf)
    PrintConf(conf)
    return DFTpyCalculator(config=conf)


def save_checkpoint(atoms, stage_index, sub_stage, dyn):
    """Save atoms + NPT thermostat/barostat internal state + progress marker."""
    state = {
        "atoms": atoms,
        "stage_index": stage_index,      # index into TEMPS just completed/at
        "sub_stage": sub_stage,          # "ramp" or "hold"
        "eta": getattr(dyn, "eta", None),
        "zeta": getattr(dyn, "zeta", None),
        "zeta_integrated": getattr(dyn, "zeta_integrated", None),
    }
    with open(CHECKPOINT_FILE, "wb") as f:
        pickle.dump(state, f)
    with open(PROGRESS_FILE, "w") as f:
        f.write(f"{stage_index},{sub_stage}\n")
    print(f"[checkpoint] saved at stage_index={stage_index} sub_stage={sub_stage}",
          flush=True)


def load_checkpoint():
    with open(CHECKPOINT_FILE, "rb") as f:
        state = pickle.load(f)
    return state


def run_stage_hold(atoms, dyn, T_target, hold_steps, traj_name, log_interval,
                    step_offset=0):
    """Run NPT hold at fixed target temperature, writing to traj_name."""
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

    handles = []
    handles.append(dyn.attach(check_stop, interval=log_interval))
    handles.append(dyn.attach(printenergy, interval=log_interval))
    handles.append(dyn.attach(traj.write, interval=log_interval))

    dyn.run(hold_steps)

    # Detach so the next stage doesn't keep writing to this traj / double logging
    for h in handles:
        try:
            dyn.observers.remove(h)
        except (ValueError, TypeError):
            pass
    traj.close()


def run_stage_ramp(atoms, dyn, T_start, T_end, ramp_steps, log_interval):
    """
    Linearly ramp the thermostat target temperature from T_start to T_end
    over ramp_steps, running `log_interval`-sized chunks and updating the
    NPT target temperature each chunk (ASE's NPT does not natively support
    an internally varying target, so we update dyn.set_temperature() and
    step forward incrementally).
    """
    n_chunks = max(1, ramp_steps // log_interval)
    temps = np.linspace(T_start, T_end, n_chunks)

    for i, T_now in enumerate(temps):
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
    parser.add_argument("--restart", action="store_true",
                         help="resume from checkpoint if one exists")
    args = parser.parse_args()

    element = args.element
    global CHECKPOINT_FILE, PROGRESS_FILE
    CHECKPOINT_FILE = f"{element}_checkpoint.pkl"
    PROGRESS_FILE = f"{element}_progress.txt"

    dt = DT_FS * units.fs
    ramp_steps = int(RAMP_TIME_PS * 1000 * units.fs / dt)
    hold_steps = int(HOLD_TIME_PS * 1000 * units.fs / dt)

    p = ELEMENT_PARAMS[element]
    B = p["bulk_modulus_GPa"] * units.GPa
    ttime = TTIME_FS * units.fs
    ptime = PTIME_FS * units.fs
    pfactor = ptime**2 * B
    externalstress = EXTERNAL_STRESS_GPA * units.GPa

    start_stage_index = 0
    start_sub_stage = "hold"  # first temperature is a hold only (no ramp before it)
    resume_eta = resume_zeta = resume_zeta_int = None

    if args.restart and os.path.isfile(CHECKPOINT_FILE):
        print(f"Restarting {element} from checkpoint {CHECKPOINT_FILE}", flush=True)
        state = load_checkpoint()
        atoms = state["atoms"]
        start_stage_index = state["stage_index"]
        start_sub_stage = state["sub_stage"]
        resume_eta = state["eta"]
        resume_zeta = state["zeta"]
        resume_zeta_int = state["zeta_integrated"]
        atoms.calc = build_calculator(element)
    else:
        print(f"Starting fresh {element} slow-melt run", flush=True)
        atoms = build_atoms(element)
        atoms.calc = build_calculator(element)
        MaxwellBoltzmannDistribution(atoms, temperature_K=TEMPS[0], force_temp=True)

    dyn = NPT(
        atoms,
        timestep=dt,
        temperature_K=TEMPS[start_stage_index],
        externalstress=externalstress,
        ttime=ttime,
        pfactor=pfactor,
        mask=np.eye(3),
    )

    # restore thermostat/barostat internal state if resuming mid-run
    if resume_eta is not None:
        dyn.eta = resume_eta
    if resume_zeta is not None:
        dyn.zeta = resume_zeta
    if resume_zeta_int is not None:
        dyn.zeta_integrated = resume_zeta_int

    for i, T in enumerate(TEMPS):
        if i < start_stage_index:
            continue  # already completed in a previous run

        traj_name = f"{element.lower()}_npt_{int(T)}K.traj"

        # RAMP: skip for the very first temperature (i == 0). Also skip if
        # we're resuming exactly at this stage with the ramp already done
        # (checkpoint says sub_stage == "hold" for this same stage index).
        skip_ramp = (i == 0) or (i == start_stage_index and start_sub_stage == "hold")
        if not skip_ramp:
            T_prev = TEMPS[i - 1]
            print(f"=== RAMP: {T_prev} K -> {T} K over {RAMP_TIME_PS} ps ===", flush=True)
            run_stage_ramp(atoms, dyn, T_prev, T, ramp_steps, LOG_INTERVAL)
            save_checkpoint(atoms, i, "ramp_done", dyn)

        print(f"=== HOLD: equilibrating at {T} K for {HOLD_TIME_PS} ps ===", flush=True)
        dyn.set_temperature(temperature_K=float(T))
        run_stage_hold(atoms, dyn, T, hold_steps, traj_name, LOG_INTERVAL)
        save_checkpoint(atoms, i + 1, "hold", dyn)

        start_sub_stage = "hold"  # subsequent iterations always need the ramp

    print("Slow-melt sequence finished successfully.", flush=True)


if __name__ == "__main__":
    main()
