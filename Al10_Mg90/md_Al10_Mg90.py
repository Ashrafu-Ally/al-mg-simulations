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
a_alloy = 3.30
c_alloy = 5.38
T = 1600

atoms = bulk("Mg", crystalstructure="hcp", a=a_alloy, c=c_alloy)
atoms = atoms * (size, size, size)

num_atoms = len(atoms)
num_al = int(round(num_atoms * 0.10))

indices = np.random.choice(num_atoms, size=num_al, replace=False)
for idx in indices:
    atoms[idx].symbol = "Al"

#atoms.set_calculator(calc)
atoms.calc = calc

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

traj = Trajectory("md_Al10_Mg90.traj", "w", atoms)
dyn.attach(check_stop, interval=interval)
dyn.attach(printenergy, interval=interval)
dyn.attach(traj.write, interval=interval)

dyn.run(5000)
