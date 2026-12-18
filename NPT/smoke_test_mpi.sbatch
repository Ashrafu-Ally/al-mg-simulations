#!/bin/bash
#SBATCH --job-name=smoke_mpi
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=8
#SBATCH --mem=16G
#SBATCH --time=00:45:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Same test on 8 MPI ranks: compare s/step with the serial smoke test.  If it is NOT faster,
# your DFTpy/pyfftw build is not parallelising over MPI (see README, section 10).
NPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
source "$NPT_DIR/env_common.sh"
srun --mpi=pmi2 -n ${SLURM_NTASKS} python md_dftpy_glass.py --wt-al 50 --tag Al50Mg50 --mode mpi --smoke
