#!/bin/bash
#SBATCH --job-name=desi_xmatch_plots
#SBATCH --partition=kipac
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=/scratch/users/kstoreyf/quaia2.0/code/slurm_desi_xmatch_plots_%j.log

set -euo pipefail
PY=/scratch/users/kstoreyf/conda/envs/quaia/bin/python
$PY /home/users/kstoreyf/quaia2.0/code/make_desi_xmatch_plots.py
