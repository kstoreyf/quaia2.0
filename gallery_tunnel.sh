#!/usr/bin/env bash
# Print the ssh tunnel command to reach the plot gallery from your laptop.
#
# The gallery server runs on a KIPAC compute node whose hostname changes every
# time the job restarts. This script finds the current node and prints a
# ready-to-run tunnel command that goes through the login node (so it uses your
# saved key, no password).
set -euo pipefail

USERNAME="${USER:-kstoreyf}"
LOGIN="${LOGIN:-sher}"

# Find the node the plot-gallery job is running on.
NODE="$(squeue -u "$USERNAME" -h -o '%N' -n plot-gallery 2>/dev/null | head -1 | tr -d '[:space:]')"

if [ -z "$NODE" ] || [ "$NODE" = "(null)" ]; then
  echo "No 'plot-gallery' job is running. Submit it first:" >&2
  echo "  sbatch gallery_server.sh" >&2
  exit 1
fi

TARGET="${NODE}.int"

echo "Gallery running on: ${NODE}"
echo
echo "From your laptop, run one of:"
echo
echo "  # persistent, auto-reconnecting (needs autossh installed)"
echo "  autossh -M 0 -N -f -L 8899:${TARGET}:8899 ${USERNAME}@${LOGIN}"
echo
echo "  # plain ssh"
echo "  ssh -N -f -L 8899:${TARGET}:8899 ${USERNAME}@${LOGIN}"
echo
echo "Then open:  http://localhost:8899/"
