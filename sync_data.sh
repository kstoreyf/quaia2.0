#!/usr/bin/env bash
#
# sync_data.sh — pull the Quaia 2.0 core data products from Sherlock to a local
# machine over SSH (rsync). The file list mirrors the "Files" table in
# docs/data.html.
#
# Run this on your LOCAL machine: it rsyncs FROM Sherlock TO here.
# Interrupting is safe — rsync -P resumes partial transfers.
# --checksum skips files whose *content* already matches, so re-running only
# re-downloads files that actually changed (not just touched/regenerated).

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
  quaia2.0.1_G20.0.fits
  selfuncs/selection_function2.0.0_NSIDE64_G20.0.fits
  selfuncs/selection_function2.0.0_NSIDE64_G20.5.fits
  selfuncs/selection_function2.0.0_NSIDE64_G20.0_zbin0.fits
  selfuncs/selection_function2.0.0_NSIDE64_G20.0_zbin1.fits
  selfuncs/selection_function2.0.0_NSIDE64_G20.5_zbin0.fits
  selfuncs/selection_function2.0.0_NSIDE64_G20.5_zbin1.fits
  selfunc_ypreds/y_pred_selection_function2.0.0_NSIDE64_G20.0.fits
  selfunc_ypreds/y_pred_selection_function2.0.0_NSIDE64_G20.5.fits
  selfunc_ypreds/y_pred_selection_function2.0.0_NSIDE64_G20.0_zbin0.fits
  selfunc_ypreds/y_pred_selection_function2.0.0_NSIDE64_G20.0_zbin1.fits
  selfunc_ypreds/y_pred_selection_function2.0.0_NSIDE64_G20.5_zbin0.fits
  selfunc_ypreds/y_pred_selection_function2.0.0_NSIDE64_G20.5_zbin1.fits
  randoms/random2.0.0_G20.0_10x.fits
  randoms/random2.0.0_G20.5_10x.fits
  randoms/random2.0.0_G20.0_zbin0_10x.fits
  randoms/random2.0.0_G20.0_zbin1_10x.fits
  randoms/random2.0.0_G20.5_zbin0_10x.fits
  randoms/random2.0.0_G20.5_zbin1_10x.fits
)

# Optionally sync only the files given as arguments:
#   ./sync_data.sh gaia_candidates_full.fits
if [[ $# -gt 0 ]]; then
  FILES=("$@")
fi

# The repo ships `data -> /scratch/...`, a symlink that's broken on any
# non-Sherlock machine. Auto-replace only that specific link with a real
# directory. Anything else — a valid symlink (running backwards on Sherlock),
# a real directory, or an unrelated broken link (running in the wrong place) —
# is left alone, so this can't delete anything by accident.
if [ -L "$LOCAL_DIR" ] && [ ! -e "$LOCAL_DIR" ]; then
  target="$(readlink "$LOCAL_DIR")"
  case "$target" in
    /scratch/*)
      rm -f "$LOCAL_DIR"
      ;;
    *)
      echo "error: $LOCAL_DIR is a broken symlink to '$target' (not the repo's /scratch link); remove it yourself and re-run" >&2
      exit 1
      ;;
  esac
fi
mkdir -p "$LOCAL_DIR"

# Write the file list to a temp file so rsync can do a single pass.
filelist="$(mktemp)"
trap 'rm -f "$filelist"' EXIT
printf '%s\n' "${FILES[@]}" > "$filelist"

rsync -avP --checksum --files-from="$filelist" "${HOST}:${REMOTE_DIR}/" "$LOCAL_DIR/"

echo "Synced ${#FILES[@]} file(s) to ${LOCAL_DIR}/"
