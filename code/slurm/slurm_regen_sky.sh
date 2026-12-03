#!/bin/bash
#SBATCH --job-name=regen_sky
#SBATCH --partition=kipac
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=/scratch/users/kstoreyf/quaia2.0/code/slurm_regen_sky_%j.log

set -euo pipefail
PY=/scratch/users/kstoreyf/conda/envs/quaia/bin/python
$PY /scratch/users/kstoreyf/quaia2.0/sky_density_galactic.py
