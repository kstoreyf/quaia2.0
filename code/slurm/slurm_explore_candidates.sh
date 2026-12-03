#!/bin/bash
#SBATCH --job-name=explore_cands
#SBATCH --partition=kipac
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/scratch/users/kstoreyf/quaia2.0/code/slurm_explore_candidates_%j.log

set -euo pipefail
PY=/scratch/users/kstoreyf/conda/envs/quaia/bin/python
$PY /home/users/kstoreyf/quaia2.0/code/explore_qso_candidates.py
