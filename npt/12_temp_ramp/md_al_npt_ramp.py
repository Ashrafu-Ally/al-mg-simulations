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
conf["PP"]["Al"] = "Al_lda.oe01.recpot"  # NOTE: verify this filename matches what's in your pp/ directory
conf["OPT"]["method"] = "TN"
conf["KEDF"]["kedf"] = "WT"
conf["JOB"]["calctype"] = "Energy Force Stress"
conf["OUTPUT"]["time"] = False
conf["OUTPUT"]["stress"] = True
conf = OptionFormat(conf)
PrintConf(conf)
calc = DFTpyCalculator(config=conf)

size = 6
a_solid = 4.05  # fcc Al lattice constant, Angstrom
atoms = bulk("Al", crystalstructure="fcc", a=a_solid, cubic=True)
atoms = atoms * (size, size, size)
atoms.calc = calc
print(f"Test system: {len(atoms)} atoms")

TEMPS = [300, 500, 700, 900, 1100, 1200, 1500, 1700, 2000]
TOTAL_PS = 10.0
DT_FS = 1.0
TOTAL_STEPS = int(TOTAL_PS * 1000 / DT_FS)
N_STEPS_PER_STAGE = TOTAL_STEPS // len(TEMPS)
TRAJ_INTERVAL = 5
PRINT_INTERVAL = 10
TARGET_P_GPa = 0.0
AL_BULK_MODULUS_GPa = 76.0
TAUT = 100 * units.fs
TAUP = 1000 * units.fs

MaxwellBoltzmannDistribution(atoms, temperature_K=TEMPS[0], force_temp=True)
Stationary(atoms)

pressure_au = TARGET_P_GPa * units.GPa
compressibility_au = (1.0 / AL_BULK_MODULUS_GPa) / units.GPa

dyn = NPTBerendsen(
    atoms,
    timestep=DT_FS * units.fs,
    temperature_K=TEMPS[0],
    pressure_au=pressure_au,
    taut=TAUT,
    taup=TAUP,
    compressibility_au=compressibility_au,
)

step = 0
current_T = TEMPS[0]


def printenergy(a=atoms):
    global step
    epot = a.get_potential_energy() / len(a)
    ekin = a.get_kinetic_energy() / len(a)
    print(
        "Step={:<6d} T_set={:<6.0f} Epot={:.5f} Ekin={:.5f} T={:.3f} Etot={:.5f}".format(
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

traj = Trajectory("10_md_al_npt_ramp.traj", "w", atoms)
dyn.attach(check_stop, interval=1)
dyn.attach(printenergy, interval=PRINT_INTERVAL)
dyn.attach(traj.write, interval=TRAJ_INTERVAL)

print(f"Total steps: {TOTAL_STEPS} ({TOTAL_PS} ps), {N_STEPS_PER_STAGE} steps/stage")

for T in TEMPS:
    current_T = T
    print(f"=== Ramp stage: T = {T} K ===")
    dyn.set_temperature(temperature_K=T)
    dyn.run(N_STEPS_PER_STAGE)

traj.close()
print("Test ramp complete:10_md_al_npt_ramp.traj")
