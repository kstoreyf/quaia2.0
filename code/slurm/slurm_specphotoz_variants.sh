#!/bin/bash
#SBATCH --job-name=spz_variant
#SBATCH --partition=kipac
#SBATCH --array=0-3
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=03:00:00
#SBATCH --output=/scratch/users/kstoreyf/quaia2.0/code/slurm_spz_variant_%A_%a.log

set -euo pipefail
export OMP_NUM_THREADS=4
PY=/scratch/users/kstoreyf/conda/envs/quaia/bin/python

case $SLURM_ARRAY_TASK_ID in
  0) V="hgboost" ;;
  1) V="resid" ;;
  2) V="robustcolors" ;;
  3) V="nowise" ;;
esac

echo "variant=$V"
$PY /home/users/kstoreyf/quaia2.0-specphotoz-variants/code/run/run_specphotoz_dr4.py --variant "$V"
