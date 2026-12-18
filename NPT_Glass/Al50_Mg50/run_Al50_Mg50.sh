#!/bin/bash
#SBATCH --job-name=Al50_Mg50_npt
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=48:00:00
#SBATCH --output=npt_Al50_Mg50_%j.out
#SBATCH --error=npt_Al50_Mg50_%j.err
#SBATCH --export=ALL
# -----------------------------------------------------------------------------
# Al50_Mg50 metallic glass, NPT melt-quench, PARALLEL MPI (16 ranks).
# DFTpy distributes the real-space / FFT grid over the MPI ranks.
# Requires mpi4py and mpi4py-fft in dftpy_env (checked below).
# Submit from this folder:   sbatch run_Al50_Mg50.sh
# If the 48 h limit is reached the Python script checkpoints and this script
# resubmits itself (up to MAX_RESUBMITS times); the run resumes automatically.
# To stop cleanly:           touch dftpy_stopfile
# -----------------------------------------------------------------------------

SCRIPT="md_Al50_Mg50_npt.py"
MAX_RESUBMITS=4
RESUBMIT_COUNT=${RESUBMIT_COUNT:-0}

module purge
module load cpu/0.17.3b
module load anaconda3/2021.05
module load gcc/10.2.0
module load slurm
# If mpi4py in dftpy_env was built against the system MPI (pip install), also load it:
# module load openmpi/4.1.1

eval "$(conda shell.bash hook)"
conda activate dftpy_env

# One MPI rank per core: no extra threads per rank
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
# Stop ~1 h before the wall limit so the checkpoint is written safely
export MAX_RUN_HOURS=47

cd "$SLURM_SUBMIT_DIR" || exit 1

echo "=================================================="
echo "Job ID     : $SLURM_JOB_ID   (resubmission #$RESUBMIT_COUNT)"
echo "Node       : $SLURM_NODELIST"
echo "MPI ranks  : $SLURM_NTASKS"
echo "Directory  : $PWD"
echo "Start      : $(date)"
echo "=================================================="

for f in "$SCRIPT" pp/Al_lda.oe01.recpot pp/Mg_lda.oe01.recpot; do
    [ -f "$f" ] || { echo "ERROR: missing $PWD/$f"; exit 1; }
done
if [ -f dftpy_stopfile ]; then
    echo "WARNING: removing leftover dftpy_stopfile"
    rm -f dftpy_stopfile
fi

# --- MPI pre-flight ----------------------------------------------------------
if ! python -c "import mpi4py, mpi4py_fft" 2>/dev/null; then
    echo "ERROR: mpi4py and/or mpi4py-fft missing in dftpy_env. Install once with:"
    echo "  conda activate dftpy_env && conda install -c conda-forge mpi4py mpi4py-fft"
    exit 1
fi

# Pick a launcher that actually gives one communicator of $SLURM_NTASKS ranks.
# (A mismatched launcher silently starts 16 independent serial copies instead.)
LAUNCH=""
for L in "srun --mpi=pmi2 -n $SLURM_NTASKS" "srun -n $SLURM_NTASKS" "mpirun -np $SLURM_NTASKS"; do
    N=$($L python -c "from mpi4py import MPI; c = MPI.COMM_WORLD; c.rank == 0 and print(c.size)" 2>/dev/null | head -n 1)
    if [ "$N" = "$SLURM_NTASKS" ]; then LAUNCH="$L"; break; fi
done
if [ -z "$LAUNCH" ]; then
    echo "ERROR: no launcher produced a $SLURM_NTASKS-rank MPI communicator."
    echo "       Check which MPI mpi4py was built with: python -c 'import mpi4py; print(mpi4py.get_config())'"
    exit 1
fi
echo "Launcher   : $LAUNCH"

# --- Run ---------------------------------------------------------------------
$LAUNCH python "$SCRIPT"
EXIT_CODE=$?

echo "=================================================="
echo "End        : $(date)"
case $EXIT_CODE in
    0)  echo "Status     : COMPLETE  -> glass_300K.xyz, npt_log.dat" ;;
    99) if [ "$RESUBMIT_COUNT" -lt "$MAX_RESUBMITS" ]; then
            echo "Status     : wall time reached, resubmitting to continue"
            sbatch --export=ALL,RESUBMIT_COUNT=$((RESUBMIT_COUNT + 1)) "$SLURM_SUBMIT_DIR/run_Al50_Mg50.sh"
        else
            echo "Status     : wall time reached, MAX_RESUBMITS hit; resubmit manually"
        fi ;;
    10) echo "Status     : stopped by dftpy_stopfile (checkpoint saved)" ;;
    3)  echo "Status     : ABORTED, temperature runaway (see log)" ;;
    4)  echo "Status     : ABORTED, NVE energy-drift test failed (see log)" ;;
    *)  echo "Status     : FAILED (exit code $EXIT_CODE), see npt_Al50_Mg50_${SLURM_JOB_ID}.err" ;;
esac
echo "=================================================="
exit $EXIT_CODE
