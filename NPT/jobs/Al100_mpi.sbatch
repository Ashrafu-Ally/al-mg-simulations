#!/bin/bash
#SBATCH --job-name=Al100_mpi
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=32
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=48:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# 100 wt% Al (pure Al) -- DFTpy-MD melt/quench, parallel MPI (32 ranks, 1 node).  sbatch jobs/Al100_mpi.sbatch
# To use a whole node instead: change to  --partition=compute --ntasks-per-node=128 --mem=0
NPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
source "$NPT_DIR/env_common.sh"
srun --mpi=pmi2 -n ${SLURM_NTASKS} python md_dftpy_glass.py --wt-al 100 --tag Al100 --mode mpi
