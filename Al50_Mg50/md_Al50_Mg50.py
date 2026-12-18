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
conf["PP"]["Al"] = "Al_lda.oe01.recpot"
conf["PP"]["Mg"] = "Mg_lda.oe01.recpot"
conf["OPT"]["method"] = "TN"
conf["KEDF"]["kedf"] = "WT"
conf["JOB"]["calctype"] = "Energy Force"
conf["OUTPUT"]["time"] = False
conf = OptionFormat(conf)
PrintConf(conf)

calc = DFTpyCalculator(config=conf)

size = 4
a_alloy = 4.25
T = 1600

atoms = bulk("Al", crystalstructure="fcc", a=a_alloy)
atoms = atoms * (size, size, size)

num_atoms = len(atoms)
num_mg = int(round(num_atoms * 0.50))

indices = np.random.choice(num_atoms, size=num_mg, replace=False)
for idx in indices:
    atoms[idx].symbol = "Mg"

atoms.set_calculator(calc)

MaxwellBoltzmannDistribution(atoms, temperature_K=T, force_temp=True)

dyn = Langevin(atoms, 2 * units.fs, temperature_K=T, friction=0.1)

step = 0
interval = 1

def printenergy(a=atoms):
    global step
    epot = a.get_potential_energy() / len(a)
    ekin = a.get_kinetic_energy() / len(a)
    print(
        "Step={:<8d} Epot={:.5f} Ekin={:.5f} T={:.3f} Etot={:.5f}".format(
            step, epot, ekin, ekin / (1.5 * units.kB), epot + ekin
        )
    )
    step += interval

def check_stop():
    if os.path.isfile("dftpy_stopfile"):
        print("Stopfile detected. Exiting simulation gracefully.")
        sys.exit(0)

traj = Trajectory("md_Al50_Mg50.traj", "w", atoms)
dyn.attach(check_stop, interval=interval)
dyn.attach(printenergy, interval=interval)
dyn.attach(traj.write, interval=interval)

dyn.run(5000)
