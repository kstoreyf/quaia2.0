#!/bin/bash
#SBATCH -p kipac
#SBATCH -J plot-gallery
#SBATCH -c 1
#SBATCH --mem=2G
#SBATCH -t 08:00:00
#SBATCH -o /home/users/kstoreyf/quaia2.0/.gallery-%j.log

set -euo pipefail

PORT=8899
echo "hostname=$(hostname)"
echo "port=$PORT"
echo "serving: /home/users/kstoreyf/quaia2.0/docs/plots"

exec python3 /home/users/kstoreyf/quaia2.0/gallery_server.py
