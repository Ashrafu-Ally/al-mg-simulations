import os
import sys
import numpy as np
from ase.build import bulk
from ase.io import read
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

# --- reduced system: 6x6x6 fcc (864 atoms) instead of 12x12x12 (6,912 atoms) ---
size = 6
a_al = 4.05
mg_fraction = 0.33

TRAJ_FILE = "md_AlMg_glass_reduced.traj"
STAGE_FILE = "stage_progress.txt"

STAGES = [
    ("melt_1100K", 1100, 2000),
    ("quench_900K", 900, 2000),
    ("quench_700K", 700, 2000),
    ("quench_500K", 500, 2000),
    ("quench_300K", 300, 2000),
]

DT_FS = 1.0
TRAJ_INTERVAL = 25
PRINT_INTERVAL = 100
TARGET_P_GPa = 0.0
BULK_MODULUS_GPa = 50.0
TAUT = 100 * units.fs
TAUP = 1000 * units.fs

resuming = os.path.isfile(STAGE_FILE) and os.path.isfile(TRAJ_FILE)

if resuming:
    with open(STAGE_FILE) as f:
        completed_idx = int(f.read().strip())
    start_idx = completed_idx + 1
    print(f"Resuming: stages 0-{completed_idx} already done, continuing from stage {start_idx}.")
    atoms = read(TRAJ_FILE, index=-1)
    atoms.calc = calc
    traj_mode = "a"
else:
    print("No checkpoint found, building fresh system.")
    start_idx = 0
    atoms = bulk("Al", crystalstructure="fcc", a=a_al) * (size, size, size)
    n_atoms = len(atoms)
    n_mg = round(mg_fraction * n_atoms)
    symbols = np.array(["Al"] * n_atoms)
    mg_idx = np.random.choice(n_atoms, size=n_mg, replace=False)
    symbols[mg_idx] = "Mg"
    atoms.set_chemical_symbols(symbols.tolist())
    atoms.calc = calc
    print(f"System: {n_atoms} atoms, {n_mg} Mg ({100*n_mg/n_atoms:.1f} at%), {n_atoms-n_mg} Al")
    MaxwellBoltzmannDistribution(atoms, temperature_K=STAGES[0][1], force_temp=True)
    Stationary(atoms)
    traj_mode = "w"

if start_idx >= len(STAGES):
    print("All stages already completed. Nothing to do.")
    sys.exit(0)

pressure_au = TARGET_P_GPa * units.GPa
compressibility_au = (1.0 / BULK_MODULUS_GPa) / units.GPa

dyn = NPTBerendsen(
    atoms,
    timestep=DT_FS * units.fs,
    temperature_K=STAGES[start_idx][1],
    pressure_au=pressure_au,
    taut=TAUT,
    taup=TAUP,
    compressibility_au=compressibility_au,
)

step = 0
current_T = STAGES[start_idx][1]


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

traj = Trajectory(TRAJ_FILE, traj_mode, atoms)
dyn.attach(check_stop, interval=1)
dyn.attach(printenergy, interval=PRINT_INTERVAL)
dyn.attach(traj.write, interval=TRAJ_INTERVAL)

for i in range(start_idx, len(STAGES)):
    name, T, n_steps = STAGES[i]
    current_T = T
    print(f"=== Stage {i} ({name}): T = {T} K, {n_steps} steps ===")
    dyn.set_temperature(temperature_K=T)
    dyn.run(n_steps)
    with open(STAGE_FILE, "w") as f:
        f.write(str(i))
    print(f"Stage {i} ({name}) complete, checkpoint written.")

traj.close()
print("All stages complete:", TRAJ_FILE)
