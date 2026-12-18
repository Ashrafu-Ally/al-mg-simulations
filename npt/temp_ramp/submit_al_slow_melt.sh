#!/bin/bash
#SBATCH --job-name=al_slow_melt
#SBATCH --partition=shared
#SBATCH --oversubscribe
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --output=al_slow_melt_%j.out
#SBATCH --error=al_slow_melt_%j.err
#SBATCH --export=ALL
#SBATCH --signal=B:USR1@120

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

echo "Job ID     : $SLURM_JOB_ID"
echo "Node       : $SLURM_NODELIST"
echo "Start      : $(date)"

cd $HOME/Quench/Al_NPT

# --- Self-resubmission on timeout ---
# If this job is killed by the walltime limit (SIGUSR1 fired 120s before
# the limit), resubmit itself with --restart so the run continues from
# the last checkpoint. This lets the full 300K->2000K slow-melt sequence
# span multiple 24h SLURM jobs automatically.

RESUBMIT=1
handle_timeout() {
    echo "Caught timeout signal at $(date), resubmitting job..."
    if [ "$RESUBMIT" -eq 1 ]; then
        sbatch "$0"
    fi
    exit 1
}
trap handle_timeout USR1

PROGRESS_FILE="Al_progress.txt"

if [ -f "$PROGRESS_FILE" ]; then
    echo "Progress file found -> resuming with --restart"
    python npt_slow_melt.py Al --restart &
else
    echo "No progress file found -> starting fresh run"
    python npt_slow_melt.py Al &
fi

wait $!

echo "End        : $(date)"
