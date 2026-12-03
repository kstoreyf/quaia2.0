#!/bin/bash
#SBATCH --job-name=selfunc_tomobin
#SBATCH --partition=kipac
#SBATCH --array=0-3
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=03:00:00
#SBATCH --output=/scratch/users/kstoreyf/quaia2.0/code/slurm_selfunc_tomobin_%A_%a.log

set -euo pipefail
PY=/scratch/users/kstoreyf/conda/envs/quaia/bin/python
cd /home/users/kstoreyf/quaia2.0/code

export OMP_NUM_THREADS=4

case $SLURM_ARRAY_TASK_ID in
  0) G_CUT="20.0"; ZBIN=0 ;;
  1) G_CUT="20.0"; ZBIN=1 ;;
  2) G_CUT="20.5"; ZBIN=0 ;;
  3) G_CUT="20.5"; ZBIN=1 ;;
esac

MAPS="dust stars m10 mcs unwise unwisescan mcsunwise zodi1.25 zodi3.4 zodi4.6"

FN_CAT="../data/quaia2.0.0_G${G_CUT}_zbin${ZBIN}.fits"
FN_PARENT="../data/quaia2.0.0_G${G_CUT}.fits"
FN_SELFUNC="../data/selfuncs/selection_function2.0.0_NSIDE64_G${G_CUT}_zbin${ZBIN}.fits"

echo "=== G cut ${G_CUT}  zbin ${ZBIN} ==="
echo "catalog:  ${FN_CAT}"
echo "parent:   ${FN_PARENT}"
echo "selfunc:  ${FN_SELFUNC}"

$PY selection_function_map.py "$FN_CAT" "$FN_SELFUNC" -p "$FN_PARENT" -m $MAPS
