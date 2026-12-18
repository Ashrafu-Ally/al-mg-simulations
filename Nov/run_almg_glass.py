
#!/usr/bin/env python3
"""
Al-Mg METALLIC GLASS SIMULATION
================================

Orbital-Free Density Functional Theory (OF-DFT)
using DFTpy and ASE.

Simulation:
    1. Create random Al-Mg atomic structure.
    2. Relax atomic positions using FIRE.
    3. Heat from 300 K to 1200 K.
    4. Hold at 1200 K.
    5. Quench from 1200 K to 300 K.

Designed for CPU-only MPI execution on SDSC Expanse.

All MPI ranks participate in DFTpy calculations.
Only rank zero writes trajectory and log files.
"""

# ============================================================
# CONFIGURATION
# ============================================================

# -------- Alloy composition --------

N_ATOMS = 64

AL_FRACTION = 0.85

DENSITY_G_CM3 = 2.55

RANDOM_SEED = 2026

MIN_SEPARATION_ANG = 2.25

MAX_PLACEMENT_ATTEMPTS = 100000


# -------- Pseudopotentials --------

PP_DIRECTORY = "./pseudopotentials"

AL_PSEUDO = "Al_lda.oe01.recpot"

MG_PSEUDO = "Mg_lda.oe01.recpot"


# -------- DFTpy settings --------

CUTOFF_EV = 600.0

KEDF = "WT"

XC = "LDA"

DENSITY_OPT_METHOD = "TN"


# -------- Initial geometry optimization --------

PREOPT_FMAX_EV_ANG = 0.30

PREOPT_MAX_STEPS = 100


# -------- Molecular dynamics --------

TIMESTEP_FS = 2.0

LANGEVIN_FRICTION = 0.01


# -------- Stage 1: Melt --------

MELT_START_K = 300.0

MELT_END_K = 1200.0

MELT_STEPS = 2000


# -------- Stage 2: Hold --------

HOLD_K = 1200.0

HOLD_STEPS = 3000


# -------- Stage 3: Quench --------

QUENCH_END_K = 300.0

QUENCH_STEPS = 9000


# -------- Output files --------

TRAJECTORY_FILE = "al85mg15_quench.traj"

THERMO_FILE = "thermo.log"

TRAJ_INTERVAL = 50

LOG_INTERVAL = 10


# ============================================================
# IMPORT LIBRARIES
# ============================================================

import os
from pathlib import Path

import numpy as np

from mpi4py import MPI

from ase import Atoms, units

from ase.data import atomic_masses, atomic_numbers

from ase.optimize import FIRE

from ase.io.trajectory import Trajectory

from ase.md.langevin import Langevin

from ase.md.velocitydistribution import (
    MaxwellBoltzmannDistribution,
    Stationary,
)

from dftpy.config import DefaultOption, OptionFormat

from dftpy.api.api4ase import DFTpyCalculator

from dftpy.mpi import MP


# ============================================================
# MPI INITIALIZATION
# ============================================================

comm = MPI.COMM_WORLD

rank = comm.Get_rank()

size = comm.Get_size()

master = rank == 0


def print_master(message):
    """Print information from rank zero only."""

    if master:
        print(message, flush=True)


# ============================================================
# CREATE RANDOM Al-Mg ATOMIC STRUCTURE
# ============================================================

def make_atoms():

    """
    Generate a random periodic Al-Mg structure.

    The simulation cell is cubic.

    Its volume is calculated from the total atomic mass
    and the requested density.

    Minimum-image distances are checked to avoid
    placing atoms too close to one another.
    """

    n_al = int(
        np.floor(N_ATOMS * AL_FRACTION + 0.5)
    )

    n_mg = N_ATOMS - n_al

    if N_ATOMS < 2:
        raise ValueError(
            "N_ATOMS must be at least 2."
        )

    if not (0.0 < AL_FRACTION < 1.0):
        raise ValueError(
            "AL_FRACTION must be between 0 and 1."
        )

    if n_al <= 0 or n_mg <= 0:
        raise ValueError(
            "Both Al and Mg must be present."
        )

    if DENSITY_G_CM3 <= 0:
        raise ValueError(
            "Density must be positive."
        )

    symbols = (
        ["Al"] * n_al
        + ["Mg"] * n_mg
    )

    rng = np.random.default_rng(RANDOM_SEED)

    rng.shuffle(symbols)

    # Total atomic mass in atomic mass units.
    mass_amu = sum(
        atomic_masses[atomic_numbers[s]]
        for s in symbols
    )

    # Convert mass and density to volume in Angstrom^3.
    volume_a3 = (
        mass_amu
        * 1.66053906660
        / DENSITY_G_CM3
    )

    length = volume_a3 ** (1.0 / 3.0)

    if MIN_SEPARATION_ANG <= 0:
        raise ValueError(
            "Minimum separation must be positive."
        )

    positions = []

    attempts = 0

    while len(positions) < N_ATOMS:

        attempts += 1

        if attempts > MAX_PLACEMENT_ATTEMPTS:
            raise RuntimeError(
                "Could not place all atoms. "
                "Reduce MIN_SEPARATION_ANG."
            )

        candidate = rng.random(3) * length

        if positions:

            delta = (
                np.asarray(positions) - candidate
            )

            # Minimum-image convention.
            delta -= length * np.rint(
                delta / length
            )

            distances = np.linalg.norm(
                delta,
                axis=1,
            )

            if np.any(
                distances < MIN_SEPARATION_ANG
            ):
                continue

        positions.append(candidate)

    atoms = Atoms(
        symbols=symbols,
        positions=positions,
        cell=[length, length, length],
        pbc=True,
    )

    return atoms, n_al, n_mg


# ============================================================
# DFTpy CALCULATOR
# ============================================================

def make_calculator(mp):

    """
    Configure the orbital-free DFT calculator.

    WT  = Wang-Teter kinetic energy functional.
    LDA = Local Density Approximation.

    Local pseudopotentials are required for Al and Mg.
    """

    pp_dir = Path(
        PP_DIRECTORY
    ).expanduser().resolve()

    for filename in (
        AL_PSEUDO,
        MG_PSEUDO,
    ):

        pp_file = pp_dir / filename

        if not pp_file.is_file():
            raise FileNotFoundError(
                f"Missing pseudopotential: {pp_file}"
            )

    config = DefaultOption()

    config["PATH"]["pppath"] = str(pp_dir)

    config["PP"]["Al"] = AL_PSEUDO

    config["PP"]["Mg"] = MG_PSEUDO

    config["GRID"]["ecut"] = CUTOFF_EV

    config["KEDF"]["kedf"] = KEDF

    config["EXC"]["xc"] = XC

    config["OPT"]["method"] = DENSITY_OPT_METHOD

    config["JOB"]["calctype"] = "Energy Force"

    config["MATH"]["reuse"] = True

    calculator = DFTpyCalculator(
        config=OptionFormat(config),
        mp=mp,
    )

    return calculator


# ============================================================
# TEMPERATURE SCHEDULE
# ============================================================

def stage_and_target(
    step,
    melt_steps,
    hold_steps,
    quench_steps,
):

    """
    Return the simulation stage and target temperature.

    The temperature changes smoothly at every MD step.
    """

    if step <= melt_steps:

        fraction = step / melt_steps

        temperature = (
            MELT_START_K
            + (MELT_END_K - MELT_START_K)
            * fraction
        )

        return "melt", temperature

    if step <= melt_steps + hold_steps:

        return "hold", HOLD_K

    fraction = (
        step - melt_steps - hold_steps
    ) / quench_steps

    temperature = (
        HOLD_K
        + (QUENCH_END_K - HOLD_K)
        * fraction
    )

    return "quench", temperature


# ============================================================
# MAIN SIMULATION
# ============================================================

def main():

    print_master(
        "======================================"
    )

    print_master(
        "Al-Mg Metallic Glass Simulation"
    )

    print_master(
        "DFTpy + ASE | CPU MPI"
    )

    print_master(
        "======================================"
    )

    if min(
        MELT_STEPS,
        HOLD_STEPS,
        QUENCH_STEPS,
        TRAJ_INTERVAL,
        LOG_INTERVAL,
    ) <= 0:
        raise ValueError(
            "Step counts and output intervals "
            "must be positive."
        )

    if TIMESTEP_FS <= 0:
        raise ValueError(
            "Timestep must be positive."
        )

    if LANGEVIN_FRICTION < 0:
        raise ValueError(
            "Friction cannot be negative."
        )

    # --------------------------------------------------------
    # TEST MODE
    # --------------------------------------------------------

    test_mode = (
        os.environ.get("ALMG_TEST", "1") == "1"
    )

    if test_mode:

        print_master(
            "Running SHORT VALIDATION TEST"
        )

        melt_steps = 10

        hold_steps = 10

        quench_steps = 20

        preopt_steps = 5

    else:

        print_master(
            "Running FULL MELT-QUENCH SIMULATION"
        )

        melt_steps = MELT_STEPS

        hold_steps = HOLD_STEPS

        quench_steps = QUENCH_STEPS

        preopt_steps = PREOPT_MAX_STEPS

    total_steps = (
        melt_steps
        + hold_steps
        + quench_steps
    )

    print_master(
        f"Total MD steps: {total_steps}"
    )

    print_master(
        f"MPI processes: {size}"
    )

    # --------------------------------------------------------
    # INITIAL ATOMIC STRUCTURE
    # --------------------------------------------------------

    atoms, n_al, n_mg = make_atoms()

    print_master(
        f"Composition: Al{n_al}Mg{n_mg}"
    )

    print_master(
        f"Number of atoms: {len(atoms)}"
    )

    print_master(
        f"Cell length: "
        f"{atoms.cell.lengths()[0]:.4f} Angstrom"
    )

    print_master(
        f"Density: {DENSITY_G_CM3} g/cm^3"
    )

    # --------------------------------------------------------
    # INITIALIZE DFTpy
    # --------------------------------------------------------

    print_master(
        "Initializing DFTpy calculator..."
    )

    mp = MP(parallel=True)

    atoms.calc = make_calculator(mp)

    # --------------------------------------------------------
    # GEOMETRY OPTIMIZATION
    # --------------------------------------------------------

    print_master(
        "Starting FIRE geometry optimization..."
    )

    optimizer = FIRE(
        atoms,
        logfile=None,
    )

    optimizer.run(
        fmax=PREOPT_FMAX_EV_ANG,
        steps=preopt_steps,
    )

    if not optimizer.converged():

        print_master(
            "WARNING: FIRE did not reach "
            "the force threshold."
        )

    print_master(
        "Geometry optimization finished."
    )

    # --------------------------------------------------------
    # INITIAL VELOCITIES
    # --------------------------------------------------------

    velocity_rng = np.random.RandomState(
        RANDOM_SEED + 1
    )

    MaxwellBoltzmannDistribution(
        atoms,
        temperature_K=MELT_START_K,
        force_temp=True,
        rng=velocity_rng,
    )

    Stationary(
        atoms,
        preserve_temperature=True,
    )

    # --------------------------------------------------------
    # LANGEVIN THERMOSTAT
    # --------------------------------------------------------

    thermostat_rng = np.random.RandomState(
        RANDOM_SEED + 2
    )

    dynamics = Langevin(
        atoms,
        TIMESTEP_FS * units.fs,
        temperature_K=MELT_START_K,
        friction=LANGEVIN_FRICTION / units.fs,
        rng=thermostat_rng,
        fixcm=True,
    )

    # --------------------------------------------------------
    # OUTPUT FILES
    # --------------------------------------------------------

    trajectory = None

    thermo_log = None

    if master:

        trajectory = Trajectory(
            TRAJECTORY_FILE,
            "w",
            atoms,
        )

        thermo_log = open(
            THERMO_FILE,
            "w",
            buffering=1,
        )

        thermo_log.write(
            "# step stage target_K "
            "instantaneous_K potential_eV total_eV\n"
        )

        thermo_log.flush()

    # --------------------------------------------------------
    # MOLECULAR DYNAMICS
    # --------------------------------------------------------

    print_master(
        "Starting molecular dynamics..."
    )

    try:

        for step in range(
            1,
            total_steps + 1,
        ):

            stage, target_k = stage_and_target(
                step,
                melt_steps,
                hold_steps,
                quench_steps,
            )

            # Update target temperature every step.
            dynamics.set_temperature(
                temperature_K=target_k
            )

            # Advance molecular dynamics by one step.
            dynamics.run(1)

            # --------------------------------------------
            # THERMODYNAMIC LOGGING
            # --------------------------------------------

            if (
                step % LOG_INTERVAL == 0
                or step == total_steps
            ):

                # All ranks evaluate energy collectively.
                potential_energy = (
                    atoms.get_potential_energy()
                )

                kinetic_energy = (
                    atoms.get_kinetic_energy()
                )

                instantaneous_temperature = (
                    atoms.get_temperature()
                )

                total_energy = (
                    potential_energy + kinetic_energy
                )

                if master:

                    thermo_log.write(
                        f"{step:7d} "
                        f"{stage:7s} "
                        f"{target_k:12.4f} "
                        f"{instantaneous_temperature:15.4f} "
                        f"{potential_energy:18.8f} "
                        f"{total_energy:18.8f}\n"
                    )

                    thermo_log.flush()

            # --------------------------------------------
            # SAVE TRAJECTORY
            # --------------------------------------------

            if (
                step % TRAJ_INTERVAL == 0
                or step == total_steps
            ):

                # Populate calculator cache on all ranks.
                atoms.get_potential_energy()

                atoms.get_forces()

                if master:

                    trajectory.write(atoms)

            # --------------------------------------------
            # PROGRESS REPORT
            # --------------------------------------------

            if master and (
                step % 10 == 0
                if test_mode
                else step % 1000 == 0
            ):

                print(
                    f"Step {step}/{total_steps} | "
                    f"Stage: {stage} | "
                    f"Target T: {target_k:.2f} K",
                    flush=True,
                )

    finally:

        if trajectory is not None:
            trajectory.close()

        if thermo_log is not None:
            thermo_log.close()

    print_master(
        "======================================"
    )

    print_master(
        "Simulation completed successfully."
    )

    print_master(
        f"Trajectory: {TRAJECTORY_FILE}"
    )

    print_master(
        f"Thermodynamic log: {THERMO_FILE}"
    )

    print_master(
        "======================================"
    )


if __name__ == "__main__":
    main()
