#!/bin/sh
# Installs bits into .simlib/chains and runs all 800 jobs of chains.R, then prints the results.
# Usage, from the project folder: sh simulation/run_chains.sh <jobs at the same time>. Each job uses 2 cores.
# It keeps the Mac awake while it works. Stop it and start it again at any time: finished jobs are kept.
set -e
export BITS_LIB=.simlib/chains
mkdir -p "$BITS_LIB" simulation/results_chains
[ -d "$BITS_LIB/bits" ] || R CMD INSTALL --preclean --clean --library="$BITS_LIB" . > /dev/null
seq 1 800 | caffeinate -is xargs -n 4 -P "${1:-3}" Rscript simulation/chains.R >> simulation/results_chains/log.txt 2>&1
Rscript simulation/summarize_chains.R
