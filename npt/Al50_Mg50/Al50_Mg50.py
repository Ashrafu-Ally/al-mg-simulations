import os
import sys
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

# 1. DFTpy configuration
conf = DefaultOption()
conf["PATH"]["pppath"] = "pp"
conf["PP"]["Al"] = "Al_lda.oe01.recpot"
conf["PP"]["Mg"] = "Mg_lda.oe01.recpot"
conf["OPT"]["method"] = "TN"
conf["KEDF"]["kedf"] = "WT"
conf["JOB"]["calctype"] = "Energy Force Stress"
conf["OUTPUT"]["time"] = False
conf = OptionFormat(conf)
PrintConf(conf)
calc = DFTpyCalculator(config=conf)

# 2. Build the Atomic System
size = 4
a_alloy = 4.29
atoms = bulk("Al", crystalstructure="fcc", a=a_alloy)
atoms = atoms * (size, size, size)
n_atoms = len(atoms)
symbols = np.array(["Al"] * n_atoms)
mg_indices = np.random.choice(n_atoms, size=n_atoms // 2, replace=False)
symbols[mg_indices] = "Mg"
atoms.set_chemical_symbols(symbols.tolist())
new_cell = cellpar_to_cell(atoms.cell.cellpar())
atoms.set_cell(new_cell, scale_atoms=True)
atoms.calc = calc

# 3. Simulation Parameters
T_melt = 1100.0
T_glass = 300.0
dt = 2.0 * units.fs

total_time_ps = 10.0
total_steps = int(total_time_ps * 1000 * units.fs / dt)
steps_equil = 3000
steps_quench = total_steps - steps_equil
log_interval = 10

B_AlMg = 60.0 * units.GPa
ttime = 20.0 * units.fs
ptime = 75.0 * units.fs
pfactor = ptime**2 * B_AlMg

externalstress = 0.0 * units.GPa

MaxwellBoltzmannDistribution(atoms, temperature_K=T_melt, force_temp=True)

dyn = NPT(
    atoms,
    timestep=dt,
    temperature_K=T_melt,
    externalstress=externalstress,
    ttime=ttime,
    pfactor=pfactor,
    mask=np.eye(3),
)

step_counter = 0
def printenergy(a=atoms):
    global step_counter
    epot = a.get_potential_energy() / len(a)
    ekin = a.get_kinetic_energy() / len(a)
    current_temp = ekin / (1.5 * units.kB)
    volume = a.get_volume()
    print("Step={:<8d} Epot={:.5f} Ekin={:.5f} T={:.3f} Etot={:.5f} Vol={:.3f}".format(
        step_counter, epot, ekin, current_temp, epot + ekin, volume
    ))
    step_counter += log_interval

def check_stop():
    if os.path.isfile("dftpy_stopfile"):
        print("Stopfile detected. Exiting simulation gracefully.")
        sys.exit(0)

traj = Trajectory("almg_npt_quench.traj", "w", atoms)
dyn.attach(check_stop, interval=log_interval)
dyn.attach(printenergy, interval=log_interval)
dyn.attach(traj.write, interval=log_interval)

# --- PHASE 1: Liquid Equilibration at 1100K (NPT, ambient pressure) ---
print("Starting Liquid AlMg Alloy NPT Equilibration at 1100K...", flush=True)
dyn.run(steps_equil)

# --- PHASE 2: Linear Quench to 300K (NPT, ambient pressure) ---
print("Starting Linear NPT Quench to 300K...", flush=True)
cooling_rate = (T_melt - T_glass) / steps_quench
for step in range(steps_quench):
    target_T = T_melt - (step * cooling_rate)
    dyn.set_temperature(temperature_K=target_T)
    dyn.run(1)

print("Simulation finished successfully.", flush=True)
