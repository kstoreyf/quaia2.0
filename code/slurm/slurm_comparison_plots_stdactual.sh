#!/bin/bash
#SBATCH --job-name=comparison_plots_stdactual
#SBATCH --partition=kipac
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=/scratch/users/kstoreyf/quaia2.0/code/slurm_comparison_plots_stdactual_%j.log

set -euo pipefail
PY=/scratch/users/kstoreyf/conda/envs/quaia/bin/python
$PY /home/users/kstoreyf/quaia2.0-specphotoz-scaling/code/make_comparison_plots.py
