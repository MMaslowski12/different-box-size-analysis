#!/usr/bin/env bash
# VMD 15 Å center in SIM_DIR, then: line1 = all-frames mean density, line2 = 10 block means (molec/Å³).
# Optional: export SIM_PSF, SIM_DCD, VMD=/path/to/vmd; use center_density.py --total-only for one line.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")" && pwd)"
: "${1:?Usage: $0 <simulation_directory>}"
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
SIM_DIR="$(cd "$1" && pwd)"
( cd "$SIM_DIR" && "$VMD_BIN" -dispdev text -eofexit -e "$ROOT/box_going_up_up_up.tcl" -args 15 . center </dev/null ) >&2
exec python3 "$ROOT/center_density.py" "$SIM_DIR"
