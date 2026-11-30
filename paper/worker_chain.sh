#!/bin/bash
# Runs, for one worker, the units of work of step 08 for the NDVI landscapes,
# then steps 09 and 10, then the remaining units of step 08. Finished units
# are skipped, so the chain can be restarted after an interruption.
# Run as: ./worker_chain.sh <worker> <nworkers>
cd "$(dirname "$0")"
export LANG=C.UTF-8 LC_ALL=C.UTF-8
Rscript R/08_benchmark_units.R "$1" "$2" ndvi || exit 1
Rscript R/09_strength_units.R "$1" "$2" || exit 1
Rscript R/10_extent_grain_units.R "$1" "$2" || exit 1
Rscript R/08_benchmark_units.R "$1" "$2" || exit 1
echo "$(date) worker $1 of $2: all units done"
