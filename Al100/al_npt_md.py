"""
Liquid Aluminum NPT Molecular Dynamics Simulation
==================================================
Method  : Orbital-Free DFT (OFDFT) via DFTpy
Ensemble: NPT (Parrinello-Rahman barostat + Nose-Hoover thermostat)
System  : 3x3x3 FCC supercell of Al (108 atoms)
Target  : T = 1023 K  (~50 K above Al melting point, 933 K)
Steps   : 500 MD steps x 2 fs = 1 ps total

Pseudopotential path : pp/al.lda.oe01.recpot (relative to this script)
Output trajectory    : md_al_npt.traj  (ASE format)
Output log           : printed to stdout / SLURM .out file

Usage
-----
    python al_npt_md.py
    # or via SLURM:
    sbatch al_npt_md.sh
"""

import os
import sys
import numpy as np

# ── DFTpy MPI bootstrap (must happen before any other DFTpy imports) ──────────
from dftpy.mpi import pmi, sprint, mp

if pmi.size > 0:
    from mpi4py import MPI
    mp.comm = MPI.COMM_WORLD

# ── DFTpy functional / grid imports ──────────────────────────────────────────
from dftpy.optimization import Optimization
from dftpy.functional import Functional, TotalFunctional
from dftpy.grid import DirectGrid
from dftpy.field import DirectField
from dftpy.ions import Ions
from dftpy.api.api4ase import DFTpyCalculator

# ── ASE imports ───────────────────────────────────────────────────────────────
from ase.lattice.cubic import FaceCenteredCubic
from ase.md.npt import NPT
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution
from ase.io.trajectory import Trajectory
from ase import units

# ─────────────────────────────────────────────────────────────────────────────
# 1. PSEUDOPOTENTIAL PATH
# ─────────────────────────────────────────────────────────────────────────────
HERE    = os.path.dirname(os.path.abspath(__file__))
PP_DIR  = os.path.join(HERE, 'pp')
PP_FILE = os.path.join(PP_DIR, 'al.lda.oe01.recpot')
PP_list = {'Al': PP_FILE}

if not os.path.isfile(PP_FILE):
    sprint(f"ERROR: Pseudopotential not found at:\n  {PP_FILE}")
    sprint("Check that al.lda.oe01.recpot exists in the local pp/ directory.")
    sys.exit(1)

sprint(f"Pseudopotential found: {PP_FILE}")

# ─────────────────────────────────────────────────────────────────────────────
# 2. SIMULATION PARAMETERS  (edit here to change the run)
# ─────────────────────────────────────────────────────────────────────────────
SEED       = 8888          # random seed for velocity initialisation
SIZE       = 3             # supercell repetitions along each axis (3x3x3 = 108 atoms)
A_LATTICE  = 4.24068463425528   # FCC lattice constant for Al at ~1000 K (Angstrom)
TEMPERATURE = 1023         # K  (~50 K above melting point of Al, 933 K)
TIMESTEP   = 2.0           # fs
N_STEPS    = 500           # total MD steps (500 x 2 fs = 1 ps)
ECUT       = 20            # plane-wave energy cutoff (Ry) for electron density grid
TRAJ_FILE  = 'md_al_npt.traj'

# Thermostat / barostat time constants
TTIME   = 10 * units.fs                         # Nose-Hoover thermostat time constant
PFACTOR = 2.0 * units.GPa * (75 * units.fs)**2  # Parrinello-Rahman barostat factor
#   pfactor = B * tau_p^2  where B ~2 GPa (bulk modulus Al near melting)
#   and tau_p = 75 fs. Adjust tau_p to change volume relaxation speed.

np.random.seed(SEED)

# ─────────────────────────────────────────────────────────────────────────────
# 3. BUILD ATOMIC STRUCTURE
# ─────────────────────────────────────────────────────────────────────────────
sprint("Building 3x3x3 FCC Al supercell ...")

atoms = FaceCenteredCubic(
    directions=[[1, 0, 0], [0, 1, 0], [0, 0, 1]],
    latticeconstant=A_LATTICE,
    symbol='Al',
    size=(SIZE, SIZE, SIZE),
    pbc=True,
)

sprint(f"  Atoms  : {len(atoms)}")
sprint(f"  Cell   : {atoms.cell.lengths()} Ang")

# ─────────────────────────────────────────────────────────────────────────────
# 4. DFTpy CALCULATOR SETUP
# ─────────────────────────────────────────────────────────────────────────────
sprint("Setting up DFTpy OFDFT calculator ...")

ions = Ions.from_ase(atoms)

# Reciprocal-space grid for electron density
grid = DirectGrid(ecut=ECUT, lattice=ions.cell, mp=mp, full=False)
rho  = DirectField(grid=grid)

# Define energy functionals
PSEUDO  = Functional(type='PSEUDO', grid=grid, ions=ions, PP_list=PP_list)
KE      = Functional(type='KEDF',   name='WT')    # Wang-Teter kinetic energy
XC      = Functional(type='XC',     name='LDA')   # LDA exchange-correlation
HARTREE = Functional(type='HARTREE')               # Hartree (classical e-e)

funcDict        = {'KE': KE, 'XC': XC, 'HARTREE': HARTREE, 'PSEUDO': PSEUDO}
EnergyEvaluator = TotalFunctional(**funcDict)

# Initial electron density: uniform jellium approximation
rho[:] = ions.get_ncharges() / ions.cell.volume

# Density optimiser (Truncated Newton)
optimizer = Optimization(EnergyEvaluator=EnergyEvaluator, optimization_method='TN')

calc = DFTpyCalculator(optimizer=optimizer, evaluator=EnergyEvaluator, rho=rho)

# Attach calculator to ASE atoms object
atoms.calc = calc

# ─────────────────────────────────────────────────────────────────────────────
# 5. INITIALISE VELOCITIES (Maxwell-Boltzmann at target temperature)
# ─────────────────────────────────────────────────────────────────────────────
MaxwellBoltzmannDistribution(atoms, temperature_K=TEMPERATURE, force_temp=True)

# ─────────────────────────────────────────────────────────────────────────────
# 6. NPT DYNAMICS
# ─────────────────────────────────────────────────────────────────────────────
sprint("Initialising NPT dynamics ...")

dyn = NPT(
    atoms,
    TIMESTEP * units.fs,          # time step
    temperature_K=TEMPERATURE,
    externalstress=0.0,           # target pressure = 0 (eV/Ang^3)
    ttime=TTIME,
    pfactor=PFACTOR,
)

# ─────────────────────────────────────────────────────────────────────────────
# 7. LOGGING AND TRAJECTORY
# ─────────────────────────────────────────────────────────────────────────────
step     = 0
interval = 1

def printenergy(a=atoms):
    """Print per-atom energies, temperature, and pressure each MD step."""
    global step, interval
    epot  = a.get_potential_energy() / len(a)
    ekin  = a.get_kinetic_energy()   / len(a)
    spot  = a.get_stress()
    press = np.sum(spot[:3]) / 3.0
    sprint(
        "Step={:<8d} Epot={:.5f} Ekin={:.5f} T={:.3f} Etot={:.5f} Press={:.5f}".format(
            step,
            epot,
            ekin,
            ekin / (1.5 * units.kB),
            epot + ekin,
            press / units.GPa,
        )
    )
    step += interval


def check_stop():
    """Graceful stop: create a file named 'dftpy_stopfile' to interrupt the run."""
    if os.path.isfile('dftpy_stopfile'):
        sprint("dftpy_stopfile detected — stopping run gracefully.")
        sys.exit(0)


traj = Trajectory(TRAJ_FILE, 'w', atoms)

dyn.attach(check_stop,  interval=interval)
dyn.attach(printenergy, interval=interval)
dyn.attach(traj.write,  interval=interval)

# ─────────────────────────────────────────────────────────────────────────────
# 8. RUN
# ─────────────────────────────────────────────────────────────────────────────
sprint("=" * 60)
sprint(f"Starting NPT MD: {N_STEPS} steps x {TIMESTEP} fs = {N_STEPS * TIMESTEP / 1000:.2f} ps")
sprint(f"Target T = {TEMPERATURE} K  |  Target P = 0 GPa")
sprint(f"Trajectory -> {TRAJ_FILE}")
sprint("=" * 60)

dyn.run(N_STEPS)

sprint("=" * 60)
sprint("MD run complete.")
sprint(f"Trajectory saved to {TRAJ_FILE}")
sprint("=" * 60)
