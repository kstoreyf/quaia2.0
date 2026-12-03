#!/bin/bash
#SBATCH --job-name=desi_xmatch
#SBATCH --partition=kipac
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/users/kstoreyf/quaia2.0/code/slurm_desi_xmatch_%j.log

set -euo pipefail

PY=/scratch/users/kstoreyf/conda/envs/quaia/bin/python
DATA=/scratch/users/kstoreyf/quaia2.0/data

$PY /home/users/kstoreyf/quaia2.0/code/make_desi_crossmatch.py \
    "$DATA/quaia_parent_dr4-result.fits" \
    "$DATA/agnqso_desi.fits" \
    "$DATA/gaia_dr4_qso_candidates_xdesi.fits"
