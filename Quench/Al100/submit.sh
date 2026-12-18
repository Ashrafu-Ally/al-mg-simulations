#!/bin/bash
#SBATCH --job-name=al_glass_quench
#SBATCH --partition=shared
#SBATCH --oversubscribe
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=24:00:00               # Increased time since quenching takes longer
#SBATCH --output=quench_%j.out
#SBATCH --error=quench_%j.err
#SBATCH --export=ALL

# Purge and safely restore working module paths
module purge
module load cpu/0.17.3b
module load anaconda3/2021.05
module load gcc/10.2.0
module load slurm

# Securely bridge conda environments
eval "$(conda shell.bash hook)"
conda activate dftpy_env

# Maximize mathematical threading execution paths
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK

echo "Job ID : $SLURM_JOB_ID"
echo "Node   : $SLURM_NODELIST"
echo "Start  : $(date)"

# Point to your correct run directory
cd $HOME/Quench/Al100

# Execute straight through the Python layer without mpirun wrapping
python quench_driver.py

echo "End   : $(date)"
