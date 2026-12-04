#!/usr/bin/env bash
# Reproduces every simulation result, number and result figure of the paper.
#   ./reproduce.sh        full pipeline (about 6 min with 2 CPUs)
# Outputs: results/tables.md, results/constants.txt, results/figures/*.pdf
set -euo pipefail
ROOT="$(cd "$(dirname "$0")" && pwd)"; cd "$ROOT"
echo "== 1/4 simulations";            scripts/run_simulations.sh
echo "== 2/4 terrain grids";          (cd code && for t in rand7 geo0 geo2; do RLC_TERRAIN=$t python3 make_terrain_grids.py; done)
echo "== 3/4 tables and constants";   (cd code && python3 make_tables.py); scripts/run_constants.sh
echo "== 4/4 result figures";         mkdir -p results/figures
(cd results/figures && python3 ../../code/make_figures.py)
echo "Results: results/tables.md, results/constants.txt; figures: results/figures/"
