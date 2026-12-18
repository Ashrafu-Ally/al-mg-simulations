import os
import sys
import numpy as np
from ase.build import bulk
from ase.md.langevin import Langevin
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution
from ase.io.trajectory import Trajectory
from ase import units
from dftpy.config import DefaultOption, OptionFormat, PrintConf
from dftpy.api.api4ase import DFTpyCalculator

np.random.seed(6666)

conf = DefaultOption()
conf["PATH"]["pppath"] = "pp"
conf["PP"]["Mg"] = "Mg_lda.oe01.recpot"
conf["OPT"]["method"] = "TN"
conf["KEDF"]["kedf"] = "WT"
conf["JOB"]["calctype"] = "Energy Force"
conf["OUTPUT"]["time"] = False
conf = OptionFormat(conf)
PrintConf(conf)

calc = DFTpyCalculator(config=conf)

size = 4
a_liquid = 3.32
c_liquid = 5.42
T = 1100

atoms = bulk("Mg", crystalstructure="hcp", a=a_liquid, c=c_liquid)
atoms = atoms * (size, size, size)
atoms.calc = calc

MaxwellBoltzmannDistribution(atoms, temperature_K=T, force_temp=True)
dyn = Langevin(atoms, 2 * units.fs, temperature_K=T, friction=0.1)

step = 0
print_interval = 1

def printenergy(a=atoms):
    global step
    epot = a.get_potential_energy() / len(a)
    ekin = a.get_kinetic_energy() / len(a)
    print(
        "Step={:<8d} Epot={:.5f} Ekin={:.5f} T={:.3f} Etot={:.5f}".format(
            step, epot, ekin, ekin / (1.5 * units.kB), epot + ekin
        )
    )
    step += print_interval

def check_stop():
    if os.path.isfile("dftpy_stopfile"):
        print("Stopfile detected. Exiting simulation gracefully.")
        sys.exit(0)
if os.path.isfile("dftpy_stopfile"):
    print("WARNING: Found existing 'dftpy_stopfile' — removing it before starting.")
    os.remove("dftpy_stopfile")

traj = Trajectory("md_Mg_liquid.traj", "w", atoms)
dyn.attach(check_stop, interval=1)
dyn.attach(printenergy, interval=1)
dyn.attach(traj.write, interval=1)

dyn.run(5000)
