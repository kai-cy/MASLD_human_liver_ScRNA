#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")/.."
mkdir -p logs

rscript="${RSCRIPT_BIN:-/usr/bin/Rscript}"
log="logs/01_gse192740_human_$(date +%Y%m%d_%H%M%S)_$$.log"

export TMPDIR="$PWD/logs"
export OPENBLAS_NUM_THREADS=4
export OMP_NUM_THREADS=4

nohup "$rscript" --vanilla scripts/01_gse192740_human_basic.R >"$log" 2>&1 </dev/null &
printf 'PID: %s\nLog: %s/%s\n' "$!" "$PWD" "$log"
