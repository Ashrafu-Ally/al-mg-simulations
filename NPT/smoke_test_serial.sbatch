#!/bin/bash
#SBATCH --job-name=smoke_ser
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=8G
#SBATCH --time=00:45:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# 125-atom, 14-step plumbing test.  Look at the s/step column in the log.
NPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
source "$NPT_DIR/env_common.sh"
python md_dftpy_glass.py --wt-al 50 --tag Al50Mg50 --mode serial --smoke
