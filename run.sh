#!/usr/bin/env bash
# Copy one .psf and one .dcd from a folder into run_input/ here, run VMD, then print
# line1 = all-frames mean density, line2 = 10 block means; save block_densities.png + block_densities_pct.png.
# Usage: $0 <folder_with_one_psf_and_one_dcd>
# Optional: export VMD=/path/to/vmd. Use .venv/bin/python3 if present (needs matplotlib).
set -euo pipefail
shopt -s nullglob
ROOT="$(cd "$(dirname "$0")" && pwd)"
if [[ -x "$ROOT/.venv/bin/python3" ]]; then
  PY="$ROOT/.venv/bin/python3"
else
  PY=python3
fi
: "${1:?Usage: $0 <simulation_directory_with_.psf_and_.dcd>}"
SRC="$(cd "$1" && pwd)"
STAGING="$ROOT/run_input"
DESKTOP_VMD="$HOME/Desktop/VMD.app/Contents/Resources/VMD.app/Contents/MacOS/VMD"
if [[ -n "${VMD:-}" ]]; then
  VMD_BIN="$VMD"
elif [[ -x "$HOME/vmd" ]]; then
  VMD_BIN="$HOME/vmd"
elif [[ -x "$DESKTOP_VMD" ]]; then
  VMD_BIN="$DESKTOP_VMD"
else
  echo "No VMD: set VMD=, or put ~/vmd, or install VMD.app on Desktop." >&2
  exit 1
fi
psfs=("$SRC"/*.psf)
dcds=("$SRC"/*.dcd)
if [[ ${#psfs[@]} -ne 1 || ${#dcds[@]} -ne 1 ]]; then
  echo "Need exactly one .psf and one .dcd in: $SRC" >&2
  echo "  found ${#psfs[@]} .psf, ${#dcds[@]} .dcd" >&2
  exit 1
fi
mkdir -p "$STAGING"
cp -f "${psfs[0]}" "$STAGING/lamina.psf"
cp -f "${dcds[0]}" "$STAGING/MD-Cycle-01.dcd"
( cd "$STAGING" && "$VMD_BIN" -dispdev text -eofexit -e "$ROOT/box_going_up_up_up.tcl" -args 15 . center </dev/null ) >&2
exec "$PY" "$ROOT/center_density.py" "$STAGING" --plot
