#!/bin/bash
#SBATCH --job-name=recover_xpsum
#SBATCH --partition=kipac
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/users/kstoreyf/quaia2.0/code/slurm_recover_xpsum_%j.log

set -euo pipefail
PY=/scratch/users/kstoreyf/conda/envs/quaia/bin/python
$PY /home/users/kstoreyf/quaia2.0/code/recover_missing_xpsummary.py
