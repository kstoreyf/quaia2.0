#!/usr/bin/env bash
#
# sync_data.sh — pull the Quaia 2.0 core data products from Sherlock to a local
# machine over SSH (rsync). The file list mirrors the "Files" table in
# docs/data.html.
#
# Run this on your LOCAL machine: it rsyncs FROM Sherlock TO here.
# Interrupting is safe — rsync -P resumes partial transfers.

set -euo pipefail

# --- configuration (edit, or override via environment) --------------------
# SSH alias for Sherlock. Define it in ~/.ssh/config on this machine, e.g.:
#   Host sher
#     HostName login.sherlock.stanford.edu
#     User kstoreyf
HOST="${SHERLOCK_HOST:-sher}"
REMOTE_DIR="/scratch/users/kstoreyf/quaia2.0/data"  # where the files live on Sherlock
LOCAL_DIR="${LOCAL_DIR:-./data}"                  # local destination directory

# Core data products (docs/data.html "Files" table).
FILES=(
  gaia_candidates_full.fits
  quasars_sdss_xgaiaall_dr4.fits
  desi_qso_xgaia_dr4.fits
  quaia2.0.0_G20.0.fits
  quaia2.0.0_G20.5.fits
)

# Optionally sync only the files given as arguments:
#   ./sync_data.sh gaia_candidates_full.fits
if [[ $# -gt 0 ]]; then
  FILES=("$@")
fi

mkdir -p "$LOCAL_DIR"

for f in "${FILES[@]}"; do
  echo "==> ${f}"
  rsync -avP "${HOST}:${REMOTE_DIR}/${f}" "$LOCAL_DIR/"
done

echo "Synced ${#FILES[@]} file(s) to ${LOCAL_DIR}/"
