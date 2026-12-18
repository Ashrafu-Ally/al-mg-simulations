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

# 1. Match your working DFTpy configurations
conf = DefaultOption()
conf["PATH"]["pppath"] = "pp"
conf["PP"]["Mg"] = "Mg_lda.oe01.recpot"   # <-- update filename to match your local pp/ directory
conf["OPT"]["method"] = "TN"
conf["KEDF"]["kedf"] = "WT"
conf["JOB"]["calctype"] = "Energy Force"
conf["OUTPUT"]["time"] = False
conf = OptionFormat(conf)
PrintConf(conf)
calc = DFTpyCalculator(config=conf)

# 2. Build the Atomic System
# Pure Mg is hexagonal close-packed (hcp) at ambient conditions.
# Experimental lattice constants: a = 3.21 A, c = 5.21 A (c/a ~ 1.624)
size = 4
a_lat = 3.21
c_lat = 5.21
atoms = bulk("Mg", crystalstructure="hcp", a=a_lat, c=c_lat)
atoms = atoms * (size, size, size)
atoms.calc = calc

# 3. Simulation Parameters
# Mg melting point is ~923 K; superheat to ensure full melting/liquid equilibration
T_melt = 1100.0
T_glass = 300.0
dt = 2.0 * units.fs       # Matching your working 2 fs timestep
steps_equil = 50000        # Steps to equilibrate the liquid at 1100K
steps_quench = 2000       # Steps to cool down from 1100K to 300K
log_interval = 10        # How often to write data

# Initialize high-temperature distribution
MaxwellBoltzmannDistribution(atoms, temperature_K=T_melt, force_temp=True)
dyn = Langevin(atoms, timestep=dt, temperature_K=T_melt, friction=0.1)

# Logging helpers
step_counter = 0
def printenergy(a=atoms):
    global step_counter
    epot = a.get_potential_energy() / len(a)
    ekin = a.get_kinetic_energy() / len(a)
    current_temp = ekin / (1.5 * units.kB)
    print("Step={:<8d} Epot={:.5f} Ekin={:.5f} T={:.3f} Etot={:.5f}".format(
        step_counter, epot, ekin, current_temp, epot + ekin
    ))
    step_counter += log_interval

def check_stop():
    if os.path.isfile("dftpy_stopfile"):
        print("Stopfile detected. Exiting simulation gracefully.")
        sys.exit(0)

# Attach standard tracking files
traj = Trajectory("mg_quench.traj", "w", atoms)
dyn.attach(check_stop, interval=log_interval)
dyn.attach(printenergy, interval=log_interval)
dyn.attach(traj.write, interval=log_interval)

# --- PHASE 1: Liquid Equilibration at 1100K ---
print("Starting Liquid Magnesium Equilibration at 1100K...", flush=True)
dyn.run(steps_equil)

# --- PHASE 2: Linear Quench to 300K ---
print("Starting Linear Quench to 300K...", flush=True)
cooling_rate = (T_melt - T_glass) / steps_quench
for step in range(steps_quench):
    # Recalculate target temperature for this step
    target_T = T_melt - (step * cooling_rate)
    dyn.set_temperature(temperature_K=target_T)
    dyn.run(1)

print("Simulation finished successfully.", flush=True)
