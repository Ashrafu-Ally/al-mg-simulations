import os
import sys
import numpy as np
from ase.build import bulk
from ase.io.trajectory import Trajectory
from ase.md.nptberendsen import NPTBerendsen
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary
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
conf["JOB"]["calctype"] = "Energy Force Stress"
conf["OUTPUT"]["time"] = False
conf["OUTPUT"]["stress"] = True
conf = OptionFormat(conf)
PrintConf(conf)
calc = DFTpyCalculator(config=conf)

size = 12
a_al = 4.05
mg_fraction = 0.33

atoms = bulk("Al", crystalstructure="fcc", a=a_al) * (size, size, size)
n_atoms = len(atoms)
n_mg = round(mg_fraction * n_atoms)
symbols = np.array(["Al"] * n_atoms)
mg_idx = np.random.choice(n_atoms, size=n_mg, replace=False)
symbols[mg_idx] = "Mg"
atoms.set_chemical_symbols(symbols.tolist())
atoms.calc = calc
print(f"System: {n_atoms} atoms, {n_mg} Mg ({100*n_mg/n_atoms:.1f} at%), {n_atoms-n_mg} Al")

T_MELT = 1100
TEMPS_QUENCH = [900, 700, 500, 300]
MELT_STEPS = 5000
STAGE_STEPS = 5000
DT_FS = 1.0
TRAJ_INTERVAL = 50
PRINT_INTERVAL = 100
TARGET_P_GPa = 0.0
BULK_MODULUS_GPa = 50.0
TAUT = 100 * units.fs
TAUP = 1000 * units.fs

MaxwellBoltzmannDistribution(atoms, temperature_K=T_MELT, force_temp=True)
Stationary(atoms)

pressure_au = TARGET_P_GPa * units.GPa
compressibility_au = (1.0 / BULK_MODULUS_GPa) / units.GPa

dyn = NPTBerendsen(
    atoms,
    timestep=DT_FS * units.fs,
    temperature_K=T_MELT,
    pressure_au=pressure_au,
    taut=TAUT,
    taup=TAUP,
    compressibility_au=compressibility_au,
)

step = 0
current_T = T_MELT


def printenergy(a=atoms):
    global step
    epot = a.get_potential_energy() / len(a)
    ekin = a.get_kinetic_energy() / len(a)
    print(
        "Step={:<8d} T_set={:<6.0f} Epot={:.5f} Ekin={:.5f} T={:.3f} Etot={:.5f}".format(
            step, current_T, epot, ekin, ekin / (1.5 * units.kB), epot + ekin
        )
    )
    step += PRINT_INTERVAL


def check_stop():
    if os.path.isfile("dftpy_stopfile"):
        print("Stopfile detected. Exiting simulation gracefully.")
        sys.exit(0)


if os.path.isfile("dftpy_stopfile"):
    os.remove("dftpy_stopfile")

traj = Trajectory("md_AlMg_glass_stepped.traj", "w", atoms)
dyn.attach(check_stop, interval=1)
dyn.attach(printenergy, interval=PRINT_INTERVAL)
dyn.attach(traj.write, interval=TRAJ_INTERVAL)

print(f"=== Melt hold: T = {T_MELT} K ===")
dyn.run(MELT_STEPS)

for T in TEMPS_QUENCH:
    current_T = T
    print(f"=== Quench stage: T = {T} K ===")
    dyn.set_temperature(temperature_K=T)
    dyn.run(STAGE_STEPS)

traj.close()
print("Stepped quench complete: md_AlMg_glass_stepped.traj")
