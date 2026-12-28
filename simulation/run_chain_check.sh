#!/bin/sh
# Runs all 300 jobs of chain_check.R with the version of bits that run_chains.sh installed, then prints the results.
# Usage, from the project folder: sh simulation/run_chain_check.sh <jobs at the same time>. Each job uses 2 cores.
# It keeps the Mac awake while it works. Stop it and start it again at any time: finished jobs are kept.
set -e
export BITS_LIB=.simlib/chains
mkdir -p simulation/results_chain_check
seq 1 300 | caffeinate -is xargs -n 3 -P "${1:-3}" Rscript simulation/chain_check.R \
  >> simulation/results_chain_check/log.txt 2>&1
Rscript simulation/chain_check.R
