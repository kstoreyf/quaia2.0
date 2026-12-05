#!/bin/bash
#SBATCH --job-name=dr3_dr4_cmp
#SBATCH --partition=kipac
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=/scratch/users/kstoreyf/quaia2.0/code/slurm_dr3_dr4_compare_%j.log

set -euo pipefail
PY=/scratch/users/kstoreyf/conda/envs/quaia/bin/python
$PY /home/users/kstoreyf/quaia2.0/code/compare_dr3_dr4_candidates.py
