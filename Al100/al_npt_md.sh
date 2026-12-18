#!/bin/bash
#SBATCH --job-name=al_npt_md
#SBATCH --partition=shared
#SBATCH --oversubscribe
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=50G
#SBATCH --time=24:00:00
#SBATCH --output=al_npt_md_%j.out
#SBATCH --error=al_npt_md_%j.err
#SBATCH --export=ALL

# ─────────────────────────────────────────────────────────────────────────────
# Environment
# ─────────────────────────────────────────────────────────────────────────────
module purge
module load cpu/0.17.3b
module load anaconda3/2021.05
module load gcc/10.2.0
module load slurm

eval "$(conda shell.bash hook)"
conda activate dftpy_env

# Keep NumPy / MKL / OpenBLAS single-threaded (1 task, no gain from extras)
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK

# ─────────────────────────────────────────────────────────────────────────────
# Job info
# ─────────────────────────────────────────────────────────────────────────────
echo "=================================================="
echo "Job ID       : $SLURM_JOB_ID"
echo "Job name     : $SLURM_JOB_NAME"
echo "Node         : $SLURM_NODELIST"
echo "CPUs/task    : $SLURM_CPUS_PER_TASK"
echo "Start time   : $(date)"
echo "=================================================="

# ─────────────────────────────────────────────────────────────────────────────
# Pre-flight checks
# ─────────────────────────────────────────────────────────────────────────────
WORKDIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
PP_FILE="$WORKDIR/pp/al.lda.oe01.recpot"
SCRIPT="al_npt_md.py"

# 1. Working directory
cd "$WORKDIR" || { echo "ERROR: Cannot cd to $WORKDIR"; exit 1; }

# 2. Pseudopotential
if [ ! -f "$PP_FILE" ]; then
    echo "ERROR: Pseudopotential not found at:"
    echo "  $PP_FILE"
    echo "Place the authorized Al pseudopotential in $WORKDIR/pp/ and resubmit."
    exit 1
fi
echo "OK: Pseudopotential found at $PP_FILE"

# 3. Python script
if [ ! -f "$SCRIPT" ]; then
    echo "ERROR: Simulation script not found: $WORKDIR/$SCRIPT"
    exit 1
fi
echo "OK: Script found: $WORKDIR/$SCRIPT"

# 4. Remove any leftover stop file from a previous run
if [ -f dftpy_stopfile ]; then
    echo "WARNING: Removing leftover dftpy_stopfile from a previous run."
    rm -f dftpy_stopfile
fi

# ─────────────────────────────────────────────────────────────────────────────
# Run
# ─────────────────────────────────────────────────────────────────────────────
echo "=================================================="
echo "Launching liquid Al NPT MD simulation ..."
echo "=================================================="

python "$SCRIPT"

EXIT_CODE=$?

# ─────────────────────────────────────────────────────────────────────────────
# Summary
# ─────────────────────────────────────────────────────────────────────────────
echo "=================================================="
echo "End time : $(date)"
if [ $EXIT_CODE -eq 0 ]; then
    echo "Status   : SUCCESS"
    echo "Output   : $WORKDIR/md_al_npt.traj"
else
    echo "Status   : FAILED (exit code $EXIT_CODE)"
    echo "Check    : al_npt_md_${SLURM_JOB_ID}.err for details"
fi
echo "=================================================="

exit $EXIT_CODE
