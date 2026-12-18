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

TRAJ_FILE = "md_AlMg_glass_reduced_continuous.traj"
PROGRESS_FILE = "progress_continuous.txt"

T_MELT = 1100
T_FINAL = 300
MELT_STEPS = 2000
COOL_STEPS = 8000
TOTAL_STEPS = MELT_STEPS + COOL_STEPS  # 10,000 steps = 10 ps, matches the stepped version's budget

DT_FS = 1.0
CHUNK = 50              # temperature schedule is updated every CHUNK steps
CHECKPOINT_INTERVAL = CHUNK  # write progress file this often (cheap: one integer)
TRAJ_INTERVAL = 25
PRINT_INTERVAL = 100
TARGET_P_GPa = 0.0
BULK_MODULUS_GPa = 50.0
TAUT = 100 * units.fs
TAUP = 1000 * units.fs


def target_temperature(elapsed_steps):
    """Piecewise schedule: hold at T_MELT, then linear ramp to T_FINAL."""
    if elapsed_steps < MELT_STEPS:
        return T_MELT
    frac = min(1.0, (elapsed_steps - MELT_STEPS) / COOL_STEPS)
    return T_MELT + frac * (T_FINAL - T_MELT)


resuming = os.path.isfile(PROGRESS_FILE) and os.path.isfile(TRAJ_FILE)

if resuming:
    with open(PROGRESS_FILE) as f:
        elapsed = int(f.read().strip())
    print(f"Resuming: {elapsed}/{TOTAL_STEPS} steps already done.")
    atoms = read(TRAJ_FILE, index=-1)
    atoms.calc = calc
    traj_mode = "a"
else:
    print("No checkpoint found, building fresh system.")
    elapsed = 0
    atoms = bulk("Al", crystalstructure="fcc", a=a_al) * (size, size, size)
    n_atoms = len(atoms)
    n_mg = round(mg_fraction * n_atoms)
    symbols = np.array(["Al"] * n_atoms)
    mg_idx = np.random.choice(n_atoms, size=n_mg, replace=False)
    symbols[mg_idx] = "Mg"
    atoms.set_chemical_symbols(symbols.tolist())
    atoms.calc = calc
    print(f"System: {n_atoms} atoms, {n_mg} Mg ({100*n_mg/n_atoms:.1f} at%), {n_atoms-n_mg} Al")
    MaxwellBoltzmannDistribution(atoms, temperature_K=T_MELT, force_temp=True)
    Stationary(atoms)
    traj_mode = "w"

if elapsed >= TOTAL_STEPS:
    print("All steps already completed. Nothing to do.")
    sys.exit(0)

pressure_au = TARGET_P_GPa * units.GPa
compressibility_au = (1.0 / BULK_MODULUS_GPa) / units.GPa

dyn = NPTBerendsen(
    atoms,
    timestep=DT_FS * units.fs,
    temperature_K=target_temperature(elapsed),
    pressure_au=pressure_au,
    taut=TAUT,
    taup=TAUP,
    compressibility_au=compressibility_au,
)

step = elapsed
current_T = target_temperature(elapsed)


def printenergy(a=atoms):
    global step
    epot = a.get_potential_energy() / len(a)
    ekin = a.get_kinetic_energy() / len(a)
    print(
        "Step={:<8d} T_set={:<7.1f} Epot={:.5f} Ekin={:.5f} T={:.3f} Etot={:.5f}".format(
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

print(f"Continuing from step {elapsed} to {TOTAL_STEPS} (melt hold {MELT_STEPS}, cool {COOL_STEPS}).")

while elapsed < TOTAL_STEPS:
    chunk_size = min(CHUNK, TOTAL_STEPS - elapsed)
    current_T = target_temperature(elapsed)
    dyn.set_temperature(temperature_K=current_T)
    dyn.run(chunk_size)
    elapsed += chunk_size
    if elapsed % CHECKPOINT_INTERVAL == 0 or elapsed >= TOTAL_STEPS:
        with open(PROGRESS_FILE, "w") as f:
            f.write(str(elapsed))

traj.close()
print("All steps complete:", TRAJ_FILE)
