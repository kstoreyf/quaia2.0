#!/bin/bash
#SBATCH --job-name=quaia_desi_xmatch
#SBATCH --partition=kipac
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/users/kstoreyf/quaia2.0/code/slurm_quaia_desi_xmatch_%j.log

set -euo pipefail

PY=/scratch/users/kstoreyf/conda/envs/quaia/bin/python
DATA=/scratch/users/kstoreyf/quaia2.0/data
OAK=/oak/stanford/orgs/kipac/users/kstoreyf/greene/gaia-quasars-lss/data

# Copy the original QUaIA catalog (G < 20.5) over to scratch.
if [ ! -f "$DATA/quaia_G20.5.fits" ]; then
    echo "Copying catalog_G20.5.fits from Oak..."
    cp "$OAK/catalog_G20.5.fits" "$DATA/quaia_G20.5.fits"
fi

$PY /home/users/kstoreyf/quaia2.0/code/make_desi_crossmatch.py \
    "$DATA/quaia_G20.5.fits" \
    "$DATA/agnqso_desi.fits" \
    "$DATA/quaia_G20.5_xdesi.fits" \
    --tmp-dir "$DATA/desi_xmatch_quaia"
