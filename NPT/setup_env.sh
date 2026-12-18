#!/bin/bash
# Run ONCE on an Expanse LOGIN node (compute nodes have no internet):  bash setup_env.sh
set -e
NPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
module purge
module load slurm cpu/0.17.3b gcc/10.2.0 openmpi/4.1.1
module load anaconda3/2021.05
eval "$(conda shell.bash hook)"
conda create -y -n dftpy python=3.10
conda activate dftpy
pip install --upgrade pip
pip install numpy scipy matplotlib "ase>=3.22" pyfftw mpi4py dftpy
python -c "import ase, dftpy, mpi4py, pyfftw; print('ASE', ase.__version__); print('DFTpy imported OK')"
echo "Environment 'dftpy' is ready. Place authorized Al/Mg pseudopotentials in: ${NPT_DIR}/pp/"
