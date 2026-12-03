#!/bin/bash
#SBATCH --job-name=selfunc
#SBATCH --partition=kipac
#SBATCH --array=0-3
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=03:00:00
#SBATCH --output=/scratch/users/kstoreyf/quaia2.0/code/slurm_selfunc_%A_%a.log

set -euo pipefail
PY=/scratch/users/kstoreyf/conda/envs/quaia/bin/python
cd /home/users/kstoreyf/quaia2.0/code

export OMP_NUM_THREADS=4

case $SLURM_ARRAY_TASK_ID in
  0) G_CUT="20.0"; NOZODI=0 ;;
  1) G_CUT="20.0"; NOZODI=1 ;;
  2) G_CUT="20.5"; NOZODI=0 ;;
  3) G_CUT="20.5"; NOZODI=1 ;;
esac

if [ "$NOZODI" = "1" ]; then
    TAG="_nozodi"
    MAPS="dust stars m10 mcs unwise unwisescan mcsunwise"
else
    TAG=""
    MAPS="dust stars m10 mcs unwise unwisescan mcsunwise zodi1.25 zodi3.4 zodi4.6"
fi

FN_CAT="../data/quaia2.0.0_G${G_CUT}.fits"
FN_SELFUNC="../data/selfuncs/selection_function2.0.0_NSIDE64_G${G_CUT}${TAG}.fits"

echo "=== G cut ${G_CUT}  nozodi=${NOZODI}  tag='${TAG}' ==="
echo "catalog: ${FN_CAT}"
echo "selfunc out: ${FN_SELFUNC}"

$PY selection_function_map.py "$FN_CAT" "$FN_SELFUNC" -m $MAPS
