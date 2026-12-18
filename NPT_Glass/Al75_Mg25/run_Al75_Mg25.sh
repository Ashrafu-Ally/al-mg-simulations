#!/bin/bash
#SBATCH --job-name=Al75_Mg25_npt
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=48:00:00
#SBATCH --output=npt_Al75_Mg25_%j.out
#SBATCH --error=npt_Al75_Mg25_%j.err
#SBATCH --export=ALL
# -----------------------------------------------------------------------------
# Al75_Mg25 metallic glass, NPT melt-quench, SINGLE CORE.
# Submit from this folder:   sbatch run_Al75_Mg25.sh
# If the 48 h limit is reached the Python script checkpoints and this script
# resubmits itself (up to MAX_RESUBMITS times); the run resumes automatically.
# To stop cleanly:           touch dftpy_stopfile
# -----------------------------------------------------------------------------

SCRIPT="md_Al75_Mg25_npt.py"
MAX_RESUBMITS=4
RESUBMIT_COUNT=${RESUBMIT_COUNT:-0}

module purge
module load cpu/0.17.3b
module load anaconda3/2021.05
module load gcc/10.2.0
module load slurm

eval "$(conda shell.bash hook)"
conda activate dftpy_env

export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
# Stop ~1 h before the wall limit so the checkpoint is written safely
export MAX_RUN_HOURS=47

cd "$SLURM_SUBMIT_DIR" || exit 1

echo "=================================================="
echo "Job ID     : $SLURM_JOB_ID   (resubmission #$RESUBMIT_COUNT)"
echo "Node       : $SLURM_NODELIST"
echo "Directory  : $PWD"
echo "Start      : $(date)"
echo "=================================================="

for f in "$SCRIPT" pp/Al_lda.oe01.recpot pp/Mg_lda.oe01.recpot; do
    [ -f "$f" ] || { echo "ERROR: missing $PWD/$f"; exit 1; }
done
if [ -f dftpy_stopfile ]; then
    echo "WARNING: removing leftover dftpy_stopfile"
    rm -f dftpy_stopfile
fi

python "$SCRIPT"
EXIT_CODE=$?

echo "=================================================="
echo "End        : $(date)"
case $EXIT_CODE in
    0)  echo "Status     : COMPLETE  -> glass_300K.xyz, npt_log.dat" ;;
    99) if [ "$RESUBMIT_COUNT" -lt "$MAX_RESUBMITS" ]; then
            echo "Status     : wall time reached, resubmitting to continue"
            sbatch --export=ALL,RESUBMIT_COUNT=$((RESUBMIT_COUNT + 1)) "$SLURM_SUBMIT_DIR/run_Al75_Mg25.sh"
        else
            echo "Status     : wall time reached, MAX_RESUBMITS hit; resubmit manually"
        fi ;;
    10) echo "Status     : stopped by dftpy_stopfile (checkpoint saved)" ;;
    3)  echo "Status     : ABORTED, temperature runaway (see log)" ;;
    4)  echo "Status     : ABORTED, NVE energy-drift test failed (see log)" ;;
    *)  echo "Status     : FAILED (exit code $EXIT_CODE), see npt_Al75_Mg25_${SLURM_JOB_ID}.err" ;;
esac
echo "=================================================="
exit $EXIT_CODE
