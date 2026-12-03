#!/bin/bash
#SBATCH --job-name=unwise_newcomp
#SBATCH --partition=kipac
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=08:00:00
#SBATCH --output=/scratch/users/kstoreyf/quaia2.0/code/slurm_unwise_newcomp_%j.log

set -euo pipefail

source /scratch/users/kstoreyf/conda/etc/profile.d/conda.sh
conda activate /scratch/users/kstoreyf/conda/envs/quaia

python /home/users/kstoreyf/quaia2.0/code/make_unwise_crossmatch.py \
  /scratch/users/kstoreyf/quaia2.0/data/new_in_complete_for_unwise.fits \
  /scratch/users/kstoreyf/quaia2.0/data/gaia_candidates_xunwise_new_in_complete.csv \
  --chunk-size 15000 \
  --concurrency 6 \
  --tmp-dir /scratch/users/kstoreyf/quaia2.0/data/unwise_new_tmp
