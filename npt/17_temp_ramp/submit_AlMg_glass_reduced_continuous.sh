#!/bin/bash
#SBATCH --job-name=AlMg_glass_reduced_cont
#SBATCH --partition=shared
#SBATCH --oversubscribe
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=48:00:00
#SBATCH --output=AlMg_glass_reduced_cont_%j.out
#SBATCH --error=AlMg_glass_reduced_cont_%j.err
#SBATCH --export=ALL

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

echo "Job ID : $SLURM_JOB_ID"
echo "Node   : $SLURM_NODELIST"
echo "Start  : $(date)"

cd $HOME/npt/17_temp_ramp

# Safe to resubmit this same script if the job times out: it will pick up
# from the last checkpointed step via progress_continuous.txt + the .traj file.
python md_AlMg_glass_reduced_continuous.py

echo "End    : $(date)"
