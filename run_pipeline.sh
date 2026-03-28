#!/usr/bin/env bash
# VMD box sweeps (10/15/20 Å) then R plots.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"
./run_box_sizes.sh
BOX_TEST_ROOT="$ROOT" Rscript "$ROOT/density_calc.r"
echo "Pipeline done."
