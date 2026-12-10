#!/bin/bash
#SBATCH --job-name=euclid_xp_subset
#SBATCH --partition=kipac
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/users/kstoreyf/quaia2.0/code/slurm_euclid_xp_subset_%j.log

set -euo pipefail
PY=/scratch/users/kstoreyf/conda/envs/quaia/bin/python
$PY /home/users/kstoreyf/quaia2.0/code/make_euclid_xp_subset.py
