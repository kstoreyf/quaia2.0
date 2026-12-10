#!/bin/bash
#SBATCH --job-name=backup_oak
#SBATCH --partition=kipac
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --time=12:00:00
#SBATCH --output=/scratch/users/kstoreyf/quaia2.0/code/slurm_backup_oak_%j.log

set -euo pipefail

SRC=/scratch/users/kstoreyf/quaia2.0/data/
DST=/oak/stanford/orgs/kipac/users/kstoreyf/quaia2.0/data/

mkdir -p "$DST"

rsync -a \
  --exclude='xp_chunks_corr_old/' \
  --exclude='gaia_dr4_qso_xp_spec_inprogress.parquet' \
  --exclude='_local_cache_desi/' \
  --exclude='_local_cache_galaxies/' \
  --exclude='_local_cache_sdss/' \
  --exclude='_local_cache_stars/' \
  "$SRC" "$DST"

echo "=== backup complete ==="
du -sh "$DST"
