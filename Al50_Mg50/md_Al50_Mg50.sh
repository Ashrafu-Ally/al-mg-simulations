#!/bin/bash
#SBATCH --job-name=Al50_Mg50_sim
#SBATCH --partition=shared
#SBATCH --oversubscribe
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=50G
#SBATCH --time=12:00:00
#SBATCH --output=alloy50_sim_%j.out
#SBATCH --error=alloy50_sim_%j.err
#SBATCH --export=ALL

module purge
module load cpu/0.17.3b
module load anaconda3/2021.05
module load gcc/10.2.0
module load slurm

eval "$(conda shell.bash hook)"
conda activate dftpy_env

pip install --user ase dftpy

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK

echo "Job ID : $SLURM_JOB_ID"
echo "Node : $SLURM_NODELIST"
echo "Start : $(date)"

cd $HOME/Al50_Mg50
python md_Al50_Mg50.py

echo "End : $(date)"
