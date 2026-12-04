#!/bin/bash
#SBATCH --job-name=specphotoz_desi
#SBATCH --partition=kipac
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=03:00:00
#SBATCH --output=/scratch/users/kstoreyf/quaia2.0/code/slurm_specphotoz_desi_%j.log

set -euo pipefail
export OMP_NUM_THREADS=4
PY=/scratch/users/kstoreyf/conda/envs/quaia/bin/python
$PY /home/users/kstoreyf/quaia2.0-desi-training/code/run/run_specphotoz_dr4.py --variant desi
