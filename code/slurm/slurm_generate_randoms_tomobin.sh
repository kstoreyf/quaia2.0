#!/bin/bash
#SBATCH --job-name=randoms_tomobin
#SBATCH --partition=kipac
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/users/kstoreyf/quaia2.0/code/slurm_generate_randoms_tomobin_%j.log

set -euo pipefail
PY=/scratch/users/kstoreyf/conda/envs/quaia/bin/python
cd /home/users/kstoreyf/quaia2.0/code

$PY run_generate_randoms_tomobin.py
