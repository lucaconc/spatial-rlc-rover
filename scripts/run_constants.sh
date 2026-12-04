#!/usr/bin/env bash
# Constants of Theorem 5.3 for the sinusoidal terrain (Section 6.1) and terrain statistics (Sections 6.1, 6.3).
# Sampled estimates: L_b and l_phi are maxima over random samples of Omega_r = {V(xi) <= r^2} (not certified bounds).
# Backstepping parameters of the paper: k1 = 0.375 1/m, k2 = 1.5 1/m, mu = 0.5, 1, 2.5 (see README for the mapping).
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"; cd "$ROOT/code"; mkdir -p "$ROOT/results"
{
RLC_K1=0.375 RLC_K2=1.5 RLC_ABARMAX=0.0458 RLC_RS=0.4 RLC_GAMS=0.5,1,2.5 RLC_M=0.05 python3 spatial_constants.py
for t in sine rand7 geo0 geo2; do RLC_TERRAIN=$t python3 terrain_stats.py; done
} | tee "$ROOT/results/constants.txt"
