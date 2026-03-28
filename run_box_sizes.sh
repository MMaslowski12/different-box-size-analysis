#!/usr/bin/env bash
# Run sliding-box analysis for several cubic box sides (Å); writes one .dat per size.
# VMD: $VMD, else ~/vmd, else ~/Desktop/VMD.app (symlink to vmd_MACOSX*). Override: export VMD=...
set -euo pipefail
cd "$(dirname "$0")"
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
OUT="${1:-box_size_outputs}"
mkdir -p "$OUT"
for s in $(seq 1 50); do
  echo "=== box side ${s} Å -> ${OUT}/box_${s}A.dat ==="
  "$VMD_BIN" -dispdev text -eofexit -e box_going_up_up_up.tcl -args "$s" "$OUT" </dev/null
done
echo "All runs finished. Dat files in $OUT/"
