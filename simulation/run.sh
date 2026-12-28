#!/bin/sh
# Usage, from the project folder: sh simulation/run.sh <first job> <last job>. Runs 6 at a time, in batches of 10.
# With the new defaults: BITS_LIB=.simlib/new_defaults BITS_RESULTS=simulation/results_new_defaults sh simulation/run.sh 1 2000
# It keeps the Mac awake while it works. Stop it and start it again at any time: finished jobs are kept.
seq "$1" 10 "$2" | caffeinate -is xargs -P 6 -I{} sh -c 'e=$(({}+9)); [ $e -gt '"$2"' ] && e='"$2"'; Rscript simulation/study.R {} $e >> ${BITS_RESULTS:-simulation/results}/log.txt 2>&1'
