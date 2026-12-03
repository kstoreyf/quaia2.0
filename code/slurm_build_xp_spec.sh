#!/bin/bash
#SBATCH --job-name=build_xp_spec
#SBATCH --partition=kipac
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/users/kstoreyf/quaia2.0/code/slurm_build_xp_spec_%j.log

set -euo pipefail
PY=/scratch/users/kstoreyf/conda/envs/quaia/bin/python
$PY /home/users/kstoreyf/quaia2.0/code/build_xp_spec.py
