#!/bin/bash
#SBATCH --job-name=spherex_z
#SBATCH --partition=kipac
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/users/kstoreyf/quaia2.0/code/slurm_spherex_z_%j.log

set -euo pipefail
export OMP_NUM_THREADS=4
PY=/scratch/users/kstoreyf/conda/envs/quaia/bin/python
$PY /home/users/kstoreyf/quaia2.0/code/run/run_spherex_z.py sdss raw_nowise
$PY /home/users/kstoreyf/quaia2.0/code/run/run_spherex_z.py desi
