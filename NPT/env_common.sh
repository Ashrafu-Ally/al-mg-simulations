#!/bin/bash
# Sourced by every job script.  Edit the module names if `module avail` on Expanse differs.
if [[ -z "${NPT_DIR:-}" ]]; then
    NPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
fi
export NPT_DIR
export CONDA_ENV=${CONDA_ENV:-dftpy}
module purge
module load slurm
module load cpu/0.17.3b gcc/10.2.0 openmpi/4.1.1
module load anaconda3/2021.05
eval "$(conda shell.bash hook)"
conda activate "${CONDA_ENV}"
export PP_DIR=${PP_DIR:-${NPT_DIR}/pp}
# one thread per MPI rank / per serial process
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONUNBUFFERED=1
cd "${NPT_DIR}"
mkdir -p logs runs
echo "host=$(hostname)  job=${SLURM_JOB_ID}  python=$(which python)"
python - << 'PY'
import ase, dftpy
print("ASE", ase.__version__, "| DFTpy", getattr(dftpy, "__version__", "?"))
PY
