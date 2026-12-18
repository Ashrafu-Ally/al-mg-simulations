#!/bin/bash
#SBATCH --job-name=almg_npt_series
#SBATCH --partition=shared
#SBATCH --oversubscribe
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --array=0-6
#SBATCH --output=almg_npt_%a_%j.out
#SBATCH --error=almg_npt_%a_%j.err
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

TEMPS=(300 500 700 900 1200 1700 2000)
T=${TEMPS[$SLURM_ARRAY_TASK_ID]}

echo "Job ID     : $SLURM_JOB_ID"
echo "Array ID   : $SLURM_ARRAY_TASK_ID"
echo "Node       : $SLURM_NODELIST"
echo "Temperature: ${T} K"
echo "Start      : $(date)"

cd $HOME/Quench/AlMg_NPT

python almg_npt_temp.py $T

echo "End   : $(date)"
