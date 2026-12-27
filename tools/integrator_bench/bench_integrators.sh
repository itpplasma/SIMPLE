#!/bin/bash
# Sweep all SIMPLE integrators on a small case and report completion, confined
# fraction, inner-solver non-convergence, and wall time. Boy-scout check that
# every integrator runs cleanly + a quick performance benchmark. Run one case at
# a time so it does not compete with production.
#
# Usage: bench_integrators.sh <simple.x> <wout.nc> <base_simple.in> [outdir]
set -u
BIN=${1:?simple.x}
WOUT=${2:?wout.nc}
BASE=${3:?base simple.in}
OUT=${4:-/tmp/integ_bench}
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}

printf '%-16s %-6s %-10s %-14s %-9s\n' integrator rc conf_frac newton_maxit wall_s
for name in rk45 expl_impl_euler impl_expl_euler midpoint gauss1 gauss2 gauss3 gauss4 lobatto3; do
  d="$OUT/$name"
  mkdir -p "$d"
  cp "$WOUT" "$d/wout.nc"
  cp "$BASE" "$d/simple.in"
  sed -i "/^ *\(integrator\|integmode\) *=/d; s/^ *&config/&\nintegrator = '$name'/" "$d/simple.in"
  cd "$d"
  t0=$(date +%s.%N)
  "$BIN" > log 2>&1
  rc=$?
  t1=$(date +%s.%N)
  wall=$(awk "BEGIN{printf \"%.2f\", $t1-$t0}")
  cf=$(tail -1 confined_fraction.dat 2>/dev/null | awk '{print $2}')
  mx=$(grep -oE '(newton1_maxit|newton2_maxit|rk_gauss_maxit|rk_lobatto_maxit|fixpoint_maxit)=[0-9]+' log | \
        awk -F= '{s+=$2} END{print s+0}')
  printf '%-16s %-6s %-10s %-14s %-9s\n' "$name" "$rc" "${cf:-NA}" "${mx:-0}" "$wall"
done
