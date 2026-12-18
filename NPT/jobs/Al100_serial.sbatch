#!/bin/bash
#SBATCH --job-name=Al100_ser
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=48:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# 100 wt% Al (pure Al) -- DFTpy-MD melt/quench, SINGLE core.  Submit from the NPT directory:  sbatch jobs/Al100_serial.sbatch
NPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
source "$NPT_DIR/env_common.sh"
python md_dftpy_glass.py --wt-al 100 --tag Al100 --mode serial
