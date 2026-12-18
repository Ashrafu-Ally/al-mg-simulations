"""
Aluminum OFDFT NPT Molecular Dynamics Simulation
DFTpy + ASE  |  3x3x3 FCC supercell  |  T = 1023 K
"""

import os
import numpy as np
from dftpy.mpi import pmi, sprint, mp
from dftpy.optimization import Optimization
from dftpy.functional import Functional, TotalFunctional
from dftpy.grid import DirectGrid
from dftpy.field import DirectField
from dftpy.ions import Ions

# -----------------------------------------------------------------------
if pmi.size > 0:
    from mpi4py import MPI
    mp.comm = MPI.COMM_WORLD
# -----------------------------------------------------------------------

from ase.lattice.cubic import FaceCenteredCubic
from ase.md.npt import NPT
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution
from ase.io.trajectory import Trajectory
from ase import units
from dftpy.api.api4ase import DFTpyCalculator

np.random.seed(8888)

# ========================== pseudopotential path ==========================
HERE = os.path.dirname(os.path.abspath(__file__))
PP_PATH = os.path.join(HERE, 'pp')
PP_list = {'Al': os.path.join(PP_PATH, 'al.lda.oe01.recpot')}

# Guard: fail immediately with a clear message if the file is missing
if not os.path.isfile(PP_list['Al']):
    raise FileNotFoundError(
        f"Pseudopotential not found: {PP_list['Al']}\n"
        f"Check that the file exists at {PP_PATH}"
    )

# ========================== atoms setup ==========================
# Ref: https://wiki.fysik.dtu.dk/ase/ase/md.html#module-ase.md
#      https://wiki.fysik.dtu.dk/ase/_modules/ase/md/npt.html#NPT

size = 3
a = 4.24068463425528   # FCC lattice constant for Al (Angstrom)
T = 1023               # Temperature in Kelvin

atoms = FaceCenteredCubic(
    directions=[[1, 0, 0], [0, 1, 0], [0, 0, 1]],
    latticeconstant=a,
    symbol="Al",
    size=(size, size, size),
    pbc=True,
)

# ========================== DFTpy setup ==========================
ions = Ions.from_ase(atoms)

grid = DirectGrid(ecut=20, lattice=ions.cell, mp=mp, full=False)
rho  = DirectField(grid=grid)

PSEUDO  = Functional(type='PSEUDO', grid=grid, ions=ions, PP_list=PP_list)
KE      = Functional(type='KEDF', name='WT')
XC      = Functional(type='XC', name='LDA')
HARTREE = Functional(type='HARTREE')

funcDict         = {'KE': KE, 'XC': XC, 'HARTREE': HARTREE, 'PSEUDO': PSEUDO}
EnergyEvaluator  = TotalFunctional(**funcDict)

# Initial electron density: uniform from total charge / volume
rho[:] = ions.get_ncharges() / ions.cell.volume

optimizer = Optimization(EnergyEvaluator=EnergyEvaluator, optimization_method='TN')
calc      = DFTpyCalculator(optimizer=optimizer, evaluator=EnergyEvaluator, rho=rho)

# ========================== MD setup ==========================
atoms.calc = calc

MaxwellBoltzmannDistribution(atoms, temperature_K=T, force_temp=True)

externalstress = 0.0
ttime          = 10 * units.fs
pfactor        = 2.0 * units.GPa * (75 * units.fs) ** 2

dyn = NPT(
    atoms,
    2 * units.fs,
    externalstress=externalstress,
    ttime=ttime,
    pfactor=pfactor,
    temperature_K=T,
)

step     = 0
interval = 1


def printenergy(a=atoms):
    """Log energy, kinetic energy, temperature, and pressure at each step."""
    global step, interval
    epot  = a.get_potential_energy() / len(a)
    ekin  = a.get_kinetic_energy() / len(a)
    spot  = a.get_stress()
    press = np.sum(spot[:3]) / 3.0
    sprint(
        "Step={:<8d} Epot={:.5f} Ekin={:.5f} T={:.3f} Etot={:.5f} Press={:.5f}".format(
            step, epot, ekin, ekin / (1.5 * units.kB), epot + ekin, press / units.GPa
        )
    )
    step += interval


def check_stop():
    """Graceful mid-run stop: touch 'dftpy_stopfile' in the run directory."""
    if os.path.isfile('dftpy_stopfile'):
        exit()


traj = Trajectory("md.traj", "w", atoms)
dyn.attach(check_stop,  interval=interval)
dyn.attach(printenergy, interval=interval)
dyn.attach(traj.write,  interval=interval)
dyn.run(500)
