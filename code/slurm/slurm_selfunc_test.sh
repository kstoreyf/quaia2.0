#!/bin/bash
#SBATCH --job-name=selfunc_test
#SBATCH --partition=kipac
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=00:30:00
#SBATCH --output=/scratch/users/kstoreyf/quaia2.0/code/slurm_selfunc_test_%j.log

set -euo pipefail
PY=/scratch/users/kstoreyf/conda/envs/quaia/bin/python
cd /home/users/kstoreyf/quaia2.0/code

export OMP_NUM_THREADS=4

$PY selection_function_map.py ../data/quaia2.0.0_G20.5.fits ../data/selfuncs/selection_function2.0.0_NSIDE64_G20.5_tinytest.fits -m dust stars m10 mcs unwise unwisescan mcsunwise zodi1.25 zodi3.4 zodi4.6 --tiny_test
