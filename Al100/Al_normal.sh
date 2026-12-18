#!/bin/bash
#SBATCH --job-name=al_md_dftpy
#SBATCH --partition=shared
#SBATCH --oversubscribe
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=50G
#SBATCH --time=24:00:00
#SBATCH --output=al_md_dftpy_%j.out
#SBATCH --error=al_md_dftpy_%j.err
#SBATCH --export=ALL

# ============================================================
# Environment setup
# ============================================================
module purge
module load cpu/0.17.3b
module load anaconda3/2021.05
module load gcc/10.2.0
module load slurm

eval "$(conda shell.bash hook)"
conda activate dftpy_env

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK

# ============================================================
# Job info
# ============================================================
echo "=========================================="
echo "Job ID       : $SLURM_JOB_ID"
echo "Job name     : $SLURM_JOB_NAME"
echo "Node         : $SLURM_NODELIST"
echo "Num tasks    : $SLURM_NTASKS"
echo "CPUs/task    : $SLURM_CPUS_PER_TASK"
echo "Start time   : $(date)"
echo "=========================================="

# ============================================================
# Working directory
# ============================================================
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR" || exit 1

# Verify pseudopotential exists before launching
PP_FILE="$SCRIPT_DIR/pp/al.lda.oe01.recpot"
if [ ! -f "$PP_FILE" ]; then
    echo "ERROR: Pseudopotential not found at $PP_FILE"
    exit 1
fi

# Remove any leftover stop file from a previous run
if [ -f dftpy_stopfile ]; then
    echo "WARNING: Removing leftover dftpy_stopfile from a previous run."
    rm -f dftpy_stopfile
fi

# ============================================================
# Run
# ============================================================
echo "Launching DFTpy NPT MD for Aluminum..."

python al_md_simulation.py

EXIT_CODE=$?

# ============================================================
# Post-run summary
# ============================================================
echo "=========================================="
echo "End time     : $(date)"
if [ $EXIT_CODE -eq 0 ]; then
    echo "Status       : SUCCESS (exit code 0)"
else
    echo "Status       : FAILED (exit code $EXIT_CODE)"
fi
echo "Output traj  : md.traj"
echo "=========================================="

exit $EXIT_CODE
