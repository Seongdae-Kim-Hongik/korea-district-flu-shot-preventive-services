#!/bin/bash
# Runs one stage of the model chain and logs its return code.

L="$(cd "$(dirname "$0")" && pwd)"; C="$L/../..";  LG=$L/logs_fh; RC=$L/run_fh_rc.log; mkdir -p "$LG"
nm="$1"; ver="$2"; only="$3"; shift 3
while [ $(pgrep -f 'bin/exec/R --no-echo' | wc -l) -ge 12 ]; do sleep 60; done
s=$(date '+%F %T'); cd "$C/01_scripts"
env ST_GRAPH="$L/graph_593.graph" ST_THREADS=1 ST_VER="$ver" ST_FH_ONLY="$only" "$@" Rscript 81fh_flu.R FLU > "$LG/${nm}_${ver}.log" 2>&1; rc=$?
echo "$s $(date '+%T') rc=$rc $nm $ver $only" >> "$RC"; exit $rc
