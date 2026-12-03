#!/bin/bash
#SBATCH --job-name=calibrate_xp
#SBATCH --partition=kipac
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=48:00:00
#SBATCH --output=/scratch/users/kstoreyf/quaia2.0/code/slurm_calibrate_xp_%j.log

set -euo pipefail
PY=/scratch/users/kstoreyf/conda/envs/quaia/bin/python
$PY /home/users/kstoreyf/quaia2.0/code/calibrate_xp_spectra.py --batch-size 2000
