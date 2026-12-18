#!/bin/bash
#SBATCH --job-name=almg_glass
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=almg_glass_%j.out
#SBATCH --error=almg_glass_%j.err

set -euo pipefail

# Use Expanse CPU software environment.
module purge
module load cpu/0.15.4
module load gcc/10.2.0
module load openmpi/4.0.4

# Prevent excessive threading.
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

# Use the existing Python environment directly.
PYTHON="$HOME/.conda/envs/dftpy_env/bin/python"

# Start with the short simulation test.
export ALMG_TEST=1

echo "========================================"
echo "Al85Mg15 Metallic Glass Simulation"
echo "========================================"
echo "Job ID: ${SLURM_JOB_ID}"
echo "Hostname: $(hostname)"
echo "MPI tasks: ${SLURM_NTASKS}"
echo "Python: ${PYTHON}"
echo "Test mode: ${ALMG_TEST}"
echo "========================================"

if [[ ! -x "$PYTHON" ]]; then
    echo "ERROR: Python executable not found."
    exit 1
fi

"$PYTHON" --version

# Confirm required scientific packages.
"$PYTHON" -c \
    "import numpy, ase, dftpy, mpi4py; print('Scientific packages imported successfully')"

# Run the DFTpy simulation using MPI.
srun --mpi=pmix_v3 -n "$SLURM_NTASKS" \
    "$PYTHON" -u run_almg_glass.py

echo "========================================"
echo "Simulation process completed."
echo "========================================"
