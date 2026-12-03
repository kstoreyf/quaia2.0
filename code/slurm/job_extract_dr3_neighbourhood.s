#!/bin/bash
#SBATCH --job-name=dr3_neigh
#SBATCH --output=/home/users/kstoreyf/quaia2.0/code/slurm_extract_dr3_neighbourhood_%j.log
#SBATCH --error=/home/users/kstoreyf/quaia2.0/code/slurm_extract_dr3_neighbourhood_%j.log
#SBATCH --partition=kipac
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G

/scratch/users/kstoreyf/conda/envs/quaia/bin/python \
  /home/users/kstoreyf/quaia2.0/code/extract_dr3_neighbourhood.py
