"""
Al40_Mg60 metallic glass: melt-quench under NPT with orbital-free DFT
===================================================================
Method   : OF-DFT (DFTpy, WT kinetic functional, LDA, Mi OEPP pseudopotentials)
Ensemble : NPT at 0.0 GPa (ASE Nose-Hoover thermostat + Parrinello-Rahman barostat)
System   : 108-atom cubic cell, Al43 Mg65 (x_Mg = 0.6019), random substitution
Run mode : parallel MPI, 16 ranks, 1 fs step, econv 1e-8 (Mg-rich: safer settings)

Protocol (all NPT, P = 0.0 GPa)
  1. Melt / equilibrate liquid  : 1200 K for 20.0 ps
  2. Linear quench              : 1200 K -> 300 K over 20.0 ps
                                  (cooling rate ~ 4.5e+13 K/s)
  3. Glass hold                 : 300 K for 10.0 ps
Before production (fresh start only) a short NVE run checks energy drift and
aborts if the forces are not energy-conserving (the Mg-rich runs overheated before).

Outputs
  npt_log.dat          step, time, T_target, T, energies, pressure, volume, density
  md_Al40_Mg60_npt.traj trajectory (every LOG_EVERY_FS)
  liquid_1200K.xyz    structure at the end of the melt stage
  glass_300K.xyz      final glass structure
  restart.traj/.json   checkpoint; rerunning the script resumes from it automatically

Exit codes: 0 done | 99 wall-time reached, checkpoint written (job script resubmits)
            10 dftpy_stopfile found | 3 temperature runaway | 4 NVE drift test failed

Usage
  sbatch run_Al40_Mg60.sh      (or: mpirun -np 16 python md_Al40_Mg60_npt.py)
"""

import os
import sys
import json
import time
import numpy as np

# -- DFTpy MPI bootstrap (must happen before the other DFTpy / ASE imports) --
from dftpy.mpi import pmi, mp

if pmi.size > 0:
    from mpi4py import MPI
    mp.comm = MPI.COMM_WORLD
    COMM, RANK = MPI.COMM_WORLD, MPI.COMM_WORLD.rank
else:
    COMM, RANK = None, 0

from dftpy.config import DefaultOption, OptionFormat, PrintConf
from dftpy.api.api4ase import DFTpyCalculator

from ase import units
from ase.io import read, write
from ase.io.trajectory import Trajectory
from ase.lattice.cubic import FaceCenteredCubic
try:
    from ase.md.melchionna import MelchionnaNPT as NPT   # ASE >= 3.27 name
except ImportError:
    from ase.md.npt import NPT
from ase.md.verlet import VelocityVerlet
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary

# =============================================================================
# 1. SETTINGS (edit here)
# =============================================================================
SYSTEM_NAME   = "Al40_Mg60"
X_MG          = 0.60            # target Mg atomic fraction
SEED          = 6666
CELL_REPS     = 3               # 3x3x3 cubic fcc -> 108 atoms

TIMESTEP_FS   = 1.0
ECONV         = 1.0e-8          # DFTpy density-optimisation energy convergence (a.u.)

T_MELT        = 1200.0
T_GLASS       = 300.0
MELT_PS       = 20.0
QUENCH_PS     = 20.0
HOLD_PS       = 10.0
PRESSURE_GPA  = 0.0

TTIME_FS      = 25.0            # thermostat time constant
PTIME_FS      = 75.0            # barostat time constant
BULK_MOD_GPA  = 30.0            # approximate bulk modulus of liquid Al-Mg (sets pfactor)

LOG_EVERY_FS        = 20.0      # log + trajectory frame interval
CHECKPOINT_EVERY_FS = 200.0     # restart file interval

T_GUARD_FACTOR = 2.0            # abort if mean T over the window exceeds factor * target
T_GUARD_WINDOW = 25             # number of log points in the window

RUN_NVE_TEST   = True
NVE_TEST_STEPS = 300
NVE_MAX_DRIFT  = 10.0           # meV/atom/ps

HERE      = os.path.dirname(os.path.abspath(__file__))
PP_DIR    = os.path.join(HERE, "pp")
PP_FILES  = {"Al": "Al_lda.oe01.recpot", "Mg": "Mg_lda.oe01.recpot"}
TRAJ_FILE = os.path.join(HERE, f"md_{SYSTEM_NAME}_npt.traj")
LOG_FILE  = os.path.join(HERE, "npt_log.dat")
RESTART_TRAJ = os.path.join(HERE, "restart.traj")
RESTART_JSON = os.path.join(HERE, "restart.json")
STOP_FILE = os.path.join(HERE, "dftpy_stopfile")
MAX_RUN_HOURS = float(os.environ.get("MAX_RUN_HOURS", "1e9"))

# =============================================================================
# 2. HELPERS
# =============================================================================
WALL_START = time.time()


def say(msg):
    if RANK == 0:
        print(msg, flush=True)


def bcast(obj):
    return COMM.bcast(obj, root=0) if COMM is not None else obj


def barrier():
    if COMM is not None:
        COMM.Barrier()


dt = TIMESTEP_FS * units.fs
N_MELT   = int(round(MELT_PS * 1000 / TIMESTEP_FS))
N_QUENCH = int(round(QUENCH_PS * 1000 / TIMESTEP_FS))
N_HOLD   = int(round(HOLD_PS * 1000 / TIMESTEP_FS))
N_TOTAL  = N_MELT + N_QUENCH + N_HOLD
LOG_EVERY  = max(1, int(round(LOG_EVERY_FS / TIMESTEP_FS)))
CKPT_EVERY = max(LOG_EVERY, int(round(CHECKPOINT_EVERY_FS / TIMESTEP_FS)))


def target_T(step):
    """Thermostat target for the step that follows `step` completed steps."""
    if step < N_MELT:
        return T_MELT
    if step < N_MELT + N_QUENCH:
        return T_MELT - (T_MELT - T_GLASS) * (step - N_MELT) / N_QUENCH
    return T_GLASS


def stage(step):
    if step < N_MELT:
        return "melt"
    if step < N_MELT + N_QUENCH:
        return "quench"
    return "hold"


def build_initial_atoms():
    # Volume per atom: linear mix of Al (16.60 A^3) and Mg (23.24 A^3), +10 % for the
    # hot liquid. The barostat sets the real density; this is only a starting guess.
    v_atom = ((1.0 - X_MG) * 16.60 + X_MG * 23.24) * 1.10
    a = (4.0 * v_atom) ** (1.0 / 3.0)
    atoms = FaceCenteredCubic(
        directions=[[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        latticeconstant=a,
        symbol="Al",
        size=(CELL_REPS, CELL_REPS, CELL_REPS),
        pbc=True,
    )
    rng = np.random.default_rng(SEED)
    n_mg = int(round(X_MG * len(atoms)))
    symbols = atoms.get_chemical_symbols()
    for i in rng.choice(len(atoms), size=n_mg, replace=False):
        symbols[i] = "Mg"
    atoms.set_chemical_symbols(symbols)
    MaxwellBoltzmannDistribution(atoms, temperature_K=T_MELT, force_temp=True, rng=rng)
    Stationary(atoms)
    return atoms, a


def temperature(a):
    return a.get_kinetic_energy() / (1.5 * units.kB * len(a))


def pressure_gpa(a):
    return -np.mean(a.get_stress(include_ideal_gas=True)[:3]) / units.GPa


def density_gcc(a):
    return a.get_masses().sum() * 1.66053907 / a.get_volume()


def write_checkpoint(a, step):
    # ase.io.write is collective under MPI (rank 0 writes), so every rank calls it
    write(RESTART_TRAJ + ".tmp", a, format="traj")
    if RANK == 0:
        os.replace(RESTART_TRAJ + ".tmp", RESTART_TRAJ)
        with open(RESTART_JSON + ".tmp", "w") as f:
            json.dump({"step": step, "stage": stage(step), "T_target": target_T(step),
                       "N_total": N_TOTAL, "timestep_fs": TIMESTEP_FS}, f, indent=1)
        os.replace(RESTART_JSON + ".tmp", RESTART_JSON)
    barrier()


# =============================================================================
# 3. DFTpy CALCULATOR
# =============================================================================
for el, fn in PP_FILES.items():
    if not os.path.isfile(os.path.join(PP_DIR, fn)):
        say(f"ERROR: pseudopotential for {el} not found: {os.path.join(PP_DIR, fn)}")
        sys.exit(1)

conf = DefaultOption()
conf["PATH"]["pppath"] = PP_DIR
conf["PP"]["Al"] = PP_FILES["Al"]
conf["PP"]["Mg"] = PP_FILES["Mg"]
conf["OPT"]["method"] = "TN"
conf["OPT"]["econv"] = ECONV
conf["KEDF"]["kedf"] = "WT"
conf["JOB"]["calctype"] = "Energy Force Stress"
conf["OUTPUT"]["time"] = False
conf["OUTPUT"]["stress"] = False
conf = OptionFormat(conf)
if RANK == 0:
    PrintConf(conf)

calc = DFTpyCalculator(config=conf, mp=mp)

# =============================================================================
# 4. STRUCTURE: fresh start or resume
# =============================================================================
start_step = 0
if os.path.isfile(RESTART_JSON) and os.path.isfile(RESTART_TRAJ):
    with open(RESTART_JSON) as f:
        state = json.load(f)
    start_step = int(state["step"])
    atoms = read(RESTART_TRAJ, index=-1)
    say(f"Resuming from checkpoint: step {start_step} ({state['stage']}, "
        f"T_target = {state['T_target']:.1f} K)")
else:
    atoms, a0 = build_initial_atoms()
    say(f"Fresh start: {len(atoms)} atoms, initial fcc a = {a0:.4f} A")
atoms.calc = calc

n_mg = atoms.get_chemical_symbols().count("Mg")
say("=" * 72)
say(f"System      : {SYSTEM_NAME}  ({len(atoms) - n_mg} Al + {n_mg} Mg, "
    f"x_Mg = {n_mg / len(atoms):.4f})")
say(f"MPI ranks   : {COMM.size if COMM is not None else 1}")
say(f"Timestep    : {TIMESTEP_FS} fs   econv = {ECONV:g}")
say(f"Steps       : melt {N_MELT} + quench {N_QUENCH} + hold {N_HOLD} = {N_TOTAL}")
say(f"Cooling rate: {(T_MELT - T_GLASS) / (QUENCH_PS * 1e-12):.2e} K/s")
say("=" * 72)

if start_step >= N_TOTAL:
    say("Run already complete according to restart.json; nothing to do.")
    sys.exit(0)

# =============================================================================
# 5. NVE ENERGY-DRIFT TEST (fresh start only)
# =============================================================================
if RUN_NVE_TEST and start_step == 0:
    say(f"NVE drift test: {NVE_TEST_STEPS} steps x {TIMESTEP_FS} fs ...")
    test_atoms = atoms.copy()
    test_atoms.calc = calc
    etot = []

    def record(a=test_atoms):
        etot.append((a.get_potential_energy() + a.get_kinetic_energy()) / len(a))

    nve = VelocityVerlet(test_atoms, timestep=dt)
    nve.attach(record, interval=1)
    nve.run(NVE_TEST_STEPS)
    t_ps = np.arange(len(etot)) * TIMESTEP_FS / 1000.0
    drift = abs(np.polyfit(t_ps, etot, 1)[0]) * 1000.0
    spread = (max(etot) - min(etot)) * 1000.0
    say(f"NVE drift test: drift = {drift:.3f} meV/atom/ps, "
        f"Etot spread = {spread:.3f} meV/atom, final T = {temperature(test_atoms):.1f} K")
    if drift > NVE_MAX_DRIFT:
        say(f"ABORT: drift above {NVE_MAX_DRIFT} meV/atom/ps. Forces are not conserving "
            f"energy; reduce TIMESTEP_FS and/or tighten ECONV before production.")
        sys.exit(4)
    say("NVE drift test passed.")
    del test_atoms

# =============================================================================
# 6. NPT DYNAMICS
# =============================================================================
dyn = NPT(
    atoms,
    timestep=dt,
    temperature_K=target_T(start_step),
    externalstress=PRESSURE_GPA * units.GPa,
    ttime=TTIME_FS * units.fs,
    pfactor=(PTIME_FS * units.fs) ** 2 * BULK_MOD_GPA * units.GPa,
    mask=np.eye(3),   # only box lengths change: a liquid has no shear stiffness to resist drift
)

traj = Trajectory(TRAJ_FILE, "a" if start_step > 0 else "w", atoms)

logf = None
if RANK == 0:
    new_log = start_step == 0 or not os.path.isfile(LOG_FILE)
    logf = open(LOG_FILE, "w" if new_log else "a")
    if new_log:
        logf.write("# step  time_ps  stage  T_target_K  T_K  Epot_eV/at  Ekin_eV/at  "
                   "Etot_eV/at  P_GPa  V_A3/at  rho_g/cm3\n")
    else:
        logf.write(f"# resumed at step {start_step}\n")
    logf.flush()

T_window = []
EXIT_CODE = {"stopfile": 10, "walltime": 99, "runaway": 3}


def on_step(a=atoms):
    step = start_step + dyn.nsteps
    dyn.set_temperature(temperature_K=target_T(step))
    if dyn.nsteps == 0:
        return  # state already logged (fresh start is logged below; restart was logged)

    if step % LOG_EVERY == 0:
        T = temperature(a)
        epot = a.get_potential_energy() / len(a)
        ekin = a.get_kinetic_energy() / len(a)
        P = pressure_gpa(a)
        if RANK == 0:
            logf.write(f"{step:8d} {step * TIMESTEP_FS / 1000:9.4f} {stage(step):>6s} "
                       f"{target_T(step):9.2f} {T:9.2f} {epot:12.6f} {ekin:10.6f} "
                       f"{epot + ekin:12.6f} {P:9.4f} {a.get_volume() / len(a):9.4f} "
                       f"{density_gcc(a):8.5f}\n")
            logf.flush()
            print(f"Step={step:<8d} {stage(step):>6s} Ttarget={target_T(step):8.2f} "
                  f"T={T:8.2f} Epot={epot:.5f} Etot={epot + ekin:.5f} P={P:7.3f}GPa "
                  f"V/at={a.get_volume() / len(a):.3f}", flush=True)
        traj.write()

        T_window.append(T / target_T(step))
        del T_window[:-T_GUARD_WINDOW]

        reason = None
        if RANK == 0:
            if os.path.isfile(STOP_FILE):
                reason = "stopfile"
            elif (len(T_window) == T_GUARD_WINDOW
                  and np.mean(T_window) > T_GUARD_FACTOR):
                reason = "runaway"
            elif (time.time() - WALL_START) / 3600.0 > MAX_RUN_HOURS:
                reason = "walltime"
        reason = bcast(reason)
        if reason is not None:
            write_checkpoint(a, step)
            if reason == "runaway":
                say(f"ABORT: mean T over last {T_GUARD_WINDOW} log points is "
                    f"{np.mean(T_window):.2f} x target. Forces are heating the system.")
            else:
                say(f"Stopping ({reason}) at step {step}; checkpoint written.")
            raise SystemExit(EXIT_CODE[reason])

    if step % CKPT_EVERY == 0:
        write_checkpoint(a, step)
    if step == N_MELT:
        write(os.path.join(HERE, f"liquid_{int(T_MELT)}K.xyz"), a, format="extxyz")


dyn.attach(on_step, interval=1)

if start_step == 0:
    # DFTpy evaluations are collective under MPI: every rank computes, rank 0 writes
    T = temperature(atoms)
    epot = atoms.get_potential_energy() / len(atoms)
    ekin = atoms.get_kinetic_energy() / len(atoms)
    P = pressure_gpa(atoms)
    traj.write()
    if RANK == 0:
        logf.write(f"{0:8d} {0.0:9.4f} {'melt':>6s} {T_MELT:9.2f} {T:9.2f} {epot:12.6f} "
                   f"{ekin:10.6f} {epot + ekin:12.6f} {P:9.4f} "
                   f"{atoms.get_volume() / len(atoms):9.4f} {density_gcc(atoms):8.5f}\n")
        logf.flush()

say(f"Running NPT from step {start_step} to {N_TOTAL} ...")
dyn.run(N_TOTAL - start_step)

write_checkpoint(atoms, N_TOTAL)
write(os.path.join(HERE, f"glass_{int(T_GLASS)}K.xyz"), atoms, format="extxyz")
say("=" * 72)
say(f"Done. Final glass: V/atom = {atoms.get_volume() / len(atoms):.4f} A^3, "
    f"density = {density_gcc(atoms):.4f} g/cm^3")
say("=" * 72)
if logf is not None:
    logf.close()
