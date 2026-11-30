#!/bin/bash
# Runs the single-process analysis steps in order, skipping steps whose
# output already exists. Used alongside the parallel benchmark workers.
cd "$(dirname "$0")"
export LANG=C.UTF-8 LC_ALL=C.UTF-8
run() { out="$1"; shift; if [ ! -f "$out" ]; then echo "$(date) start $*"; Rscript "$@" || exit 1; fi; }
run output/tables/decomposition_time_landscape.csv R/12_decompose_time.R landscape
run output/tables/decomposition_time_w15.csv R/12_decompose_time.R windows
run output/tables/decomposition_check_ties.csv R/14_decompose_check.R
run output/tables/decomposition_time_scale.csv R/12_decompose_time.R scale
run output/tables/decomposition_time_studyarea.csv R/12_decompose_time.R maps
run output/tables/decomposition_space_landscapes.csv R/13_decompose_space.R landscapes
run output/tables/decomposition_space_windows.csv R/13_decompose_space.R windows
run output/tables/target_ties_check.csv R/19_checks.R
run output/tables/benchmark_geodiv_centred_summary.csv R/11_geodiv_centred.R
echo "$(date) serial steps done"
