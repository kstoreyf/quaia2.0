#!/bin/bash
#SBATCH --job-name=desi_download
#SBATCH --partition=kipac
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/users/kstoreyf/quaia2.0/code/slurm_desi_download_%j.log

set -euo pipefail

URL="https://data.desi.lbl.gov/public/dr1/vac/dr1/agnqso/v1.0/agnqso_desi.fits"
DEST="/scratch/users/kstoreyf/quaia2.0/data/agnqso_desi.fits"
SHA256_EXPECTED="bf0b8da6e23915db6fa4fa35d2da19c15bd46ba20e6bb69172b133596b2bc2ad"

echo "Downloading $URL -> $DEST"
curl -fL --retry 3 --retry-delay 10 -C - -o "$DEST" "$URL"

echo "Verifying checksum..."
echo "$SHA256_EXPECTED  $DEST" | sha256sum -c -

ls -la "$DEST"
echo "Done."
