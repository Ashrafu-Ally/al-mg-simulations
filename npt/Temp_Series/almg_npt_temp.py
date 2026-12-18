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

# 1. Read target temperature from command line
if len(sys.argv) < 2:
    print("Usage: python almg_npt_temp.py <temperature_K>")
    sys.exit(1)
T_target = float(sys.argv[1])
print(f"Target temperature: {T_target} K", flush=True)

# 2. DFTpy configuration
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

# 3. Build the Atomic System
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

# 4. Simulation Parameters
dt = 2.0 * units.fs
total_time_ps = 10.0
total_steps = int(total_time_ps * 1000 * units.fs / dt)
log_interval = 10

B_AlMg = 60.0 * units.GPa
ttime = 20.0 * units.fs
ptime = 75.0 * units.fs
pfactor = ptime**2 * B_AlMg

externalstress = 0.0 * units.GPa

MaxwellBoltzmannDistribution(atoms, temperature_K=T_target, force_temp=True)

dyn = NPT(
    atoms,
    timestep=dt,
    temperature_K=T_target,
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

traj_name = f"almg_npt_{int(T_target)}K.traj"
traj = Trajectory(traj_name, "w", atoms)
dyn.attach(check_stop, interval=log_interval)
dyn.attach(printenergy, interval=log_interval)
dyn.attach(traj.write, interval=log_interval)

# --- PHASE 1: Isothermal NPT Equilibration at Target Temperature ---
print(f"Starting AlMg NPT Equilibration at {T_target} K...", flush=True)
dyn.run(total_steps)

print("Simulation finished successfully.", flush=True)
