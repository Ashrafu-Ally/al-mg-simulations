#!/bin/bash
#SBATCH --job-name=al_glass_quench
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=200G
#SBATCH --time=48:00:00
#SBATCH --output=al_glass_quench_%j.out
#SBATCH --error=al_glass_quench_%j.err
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

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR" || exit 1

RESUBMIT=1
handle_timeout() {
    echo "Caught timeout signal at $(date), resubmitting job..."
    if [ "$RESUBMIT" -eq 1 ]; then
        sbatch "$0"
    fi
    exit 1
}
trap handle_timeout USR1

PROGRESS_FILE="Al_glass_progress.txt"
if [ -f "$PROGRESS_FILE" ]; then
    echo "Progress file found -> resuming with --restart"
    python npt_heat_hold_cool_al.py --cooling_rate 1e13 --restart &
else
    echo "No progress file found -> starting fresh run"
    python npt_heat_hold_cool_al.py --cooling_rate 1e13 &
fi
wait $!

echo "End        : $(date)"
