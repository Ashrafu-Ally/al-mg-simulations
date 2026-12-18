#!/bin/bash
# Usage:  bash submit_all.sh [serial|mpi|all]     (default: all)  -- run from anywhere
NPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
cd "$NPT_DIR" || exit 1
mkdir -p logs runs
which=${1:-all}
for f in jobs/*_${which/all/*}.sbatch; do
    [ -e "$f" ] && sbatch "$f"
done
squeue -u "$USER"
