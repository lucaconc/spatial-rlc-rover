#!/usr/bin/env bash
# All simulation runs of Section 6 (30 runs; 30 laps, 60 for the D_* discretization study). Results: results/<name>.npz and .log
# Usage: scripts/run_simulations.sh [parallel jobs, default: number of CPUs]
# Arguments of simulate_spatial.py: MODE SPEED LAPS OUT d0 psi0 gamma [dt]
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"; cd "$ROOT/code"; mkdir -p "$ROOT/results"
J="${1:-$(nproc 2>/dev/null || echo 2)}"; RES="$ROOT/results"
# name  env                                                      arguments
{
cat <<JOBS
S_n_c        RLC_K1=0.5625 RLC_K2=1.5                          none    const 30 0.25 0.02 0.5
S_n_v        RLC_K1=0.5625 RLC_K2=1.5                          none    vary  30 0.25 0.02 0.5
S_t_c        RLC_K1=0.5625 RLC_K2=1.5                          time    const 30 0.25 0.02 0.5
S_t_v        RLC_K1=0.5625 RLC_K2=1.5                          time    vary  30 0.25 0.02 0.5
S_sp_c       RLC_K1=0.5625 RLC_K2=1.5                          spatial const 30 0.25 0.02 0.5
S_sp_v       RLC_K1=0.5625 RLC_K2=1.5                          spatial vary  30 0.25 0.02 0.5
S_sp_v_g1    RLC_K1=0.5625 RLC_K2=1.5                          spatial vary  30 0.25 0.02 0.25
S_sp_v_g5    RLC_K1=0.5625 RLC_K2=1.5                          spatial vary  30 0.25 0.02 1.25
S_sp_v_on    RLC_K1=0.5625 RLC_K2=1.5                          spatial vary  30 0    0    0.5
S_sp_v_dt    RLC_K1=0.5625 RLC_K2=1.5                          spatial vary  30 0.25 0.02 0.5 0.0025
S_t_c_star   RLC_K1=0.5625 RLC_K2=1.5 RLC_TPER=21.183008       time    const 30 0.25 0.02 0.5
D_sp_v       RLC_K1=0.5625 RLC_K2=1.5                          spatial vary  60 0.25 0.02 0.5 0.005
D_sp_v_dt    RLC_K1=0.5625 RLC_K2=1.5                          spatial vary  60 0.25 0.02 0.5 0.0025
D_sp_v_ds    RLC_K1=0.5625 RLC_K2=1.5 RLC_DS=0.005             spatial vary  60 0.25 0.02 0.5 0.005
D_sp_v_both  RLC_K1=0.5625 RLC_K2=1.5 RLC_DS=0.005             spatial vary  60 0.25 0.02 0.5 0.0025
D_sp_c       RLC_K1=0.5625 RLC_K2=1.5                          spatial const 60 0.25 0.02 0.5 0.005
JOBS
for T in rand7:0.05 geo0:0.2 geo2:0.2; do t=${T%%:*}; m=${T##*:}
  for mode in none time spatial; do
    echo "R_${t}_${mode} RLC_K1=0.5625 RLC_K2=1.5 RLC_TERRAIN=$t RLC_M=$m $mode vary 30 0.25 0.02 0.5"; done; done
# feedback alone with the matched gains k1 + gamma p2 = 0.9375, k2 + gamma p3 = 2.5
echo "MF_sine_const RLC_K1=0.9375 RLC_K2=2.5 none const 30 0.25 0.02 0.5"
for T in sine:0.05 rand7:0.05 geo0:0.2 geo2:0.2; do t=${T%%:*}; m=${T##*:}
  echo "MF_${t}_vary RLC_K1=0.9375 RLC_K2=2.5 RLC_TERRAIN=$t RLC_M=$m none vary 30 0.25 0.02 0.5"; done
} | xargs -P "$J" -L 1 bash -c '
  name=$0; envs=(); args=()
  for a in "$@"; do if [[ $a == RLC_*=* ]]; then envs+=("$a"); else args+=("$a"); fi; done
  set -- "${args[@]}"; mode=$1; speed=$2; laps=$3; shift 3
  env RLC_P2=0.75 RLC_P3=2 "${envs[@]}" python3 simulate_spatial.py "$mode" "$speed" "$laps" "'"$RES"'/$name.npz" "$@" > "'"$RES"'/$name.log" 2>&1 && echo "done $name"'
