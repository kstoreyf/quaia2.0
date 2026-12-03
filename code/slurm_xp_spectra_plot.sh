#!/bin/bash
#SBATCH --job-name=xp_spec_plot
#SBATCH --partition=kipac
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=/scratch/users/kstoreyf/quaia2.0/code/slurm_xp_spec_plot_%j.log

set -euo pipefail
PY=/scratch/users/kstoreyf/conda/envs/quaia/bin/python
$PY /home/users/kstoreyf/quaia2.0/code/make_xp_spectra_plot.py
