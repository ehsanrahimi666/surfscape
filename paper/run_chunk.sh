#!/bin/bash
# Runs the units of work of steps 09, 11, 10 and 08, in this order, for one
# worker, and starts no unit that would not finish before a deadline given in
# seconds from now. Finished units are kept, so the call can be repeated until
# every unit is done.
# Run as: ./run_chunk.sh <seconds> <worker> <nworkers>
cd "$(dirname "$0")"
export LANG=C.UTF-8 LC_ALL=C.UTF-8
export UNIT_DEADLINE=$(( $(date +%s) + $1 ))
for s in R/09_strength_units.R R/11_geodiv_centred.R R/10_extent_grain_units.R R/08_benchmark_units.R; do
  [ "$(date +%s)" -lt "$UNIT_DEADLINE" ] || break
  Rscript "$s" "$2" "$3" || exit 1
done
