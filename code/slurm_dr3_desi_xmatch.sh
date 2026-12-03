#!/bin/bash
#SBATCH --job-name=dr3_desi_xmatch
#SBATCH --partition=kipac
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/users/kstoreyf/quaia2.0/code/slurm_dr3_desi_xmatch_%j.log

set -euo pipefail

PY=/scratch/users/kstoreyf/conda/envs/quaia/bin/python
DATA=/scratch/users/kstoreyf/quaia2.0/data

# Decompress DR3 candidates so the crossmatch can use memmap'd columnar reads.
if [ ! -f "$DATA/gaia_dr3_qso_candidates.fits" ]; then
    echo "Decompressing DR3 candidates..."
    gunzip -c "$DATA/gaia_dr3_qso_candidates.fits.gz" > "$DATA/gaia_dr3_qso_candidates.fits"
fi

$PY /home/users/kstoreyf/quaia2.0/code/make_desi_crossmatch.py \
    "$DATA/gaia_dr3_qso_candidates.fits" \
    "$DATA/agnqso_desi.fits" \
    "$DATA/gaia_dr3_qso_candidates_xdesi.fits" \
    --tmp-dir "$DATA/desi_xmatch_dr3"
