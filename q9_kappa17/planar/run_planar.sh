#!/bin/sh
# run_planar.sh -- step 1 of the proof of kappa(M_2(F_9)) = 17: the 252 orbit cases of the planar model
# PM(9,16) with options PTSOFR, mu <= 4, E_rho <= 1 (EMAX=1; note Theorem 4.6(d)) and the size-17 profiles
# relaxed to all candidates (profiles_relax17.txt).  Resumable: cases whose log already has a RESULT line are skipped.
#
# usage: sh run_planar.sh [SOLVER] [OUTDIR] [JOBS]
#   SOLVER  cadical153 (default; logs in logs/relaxE1_cadical) or kissat404 (logs in logs/relaxE1_kissat)
#   OUTDIR  directory for the case logs (default: a fresh directory planar_run_SOLVER in the current directory)
#   JOBS    number of parallel jobs (default 4)
# Environment: PYTHON (default python3) must have python-sat installed.
HERE=$(cd "$(dirname "$0")" && pwd)
SOLVER=${1:-cadical153}
OUT=${2:-planar_run_$SOLVER}
JOBS=${3:-4}
PY=${PYTHON:-python3}
mkdir -p "$OUT"
for i in $(seq 0 251); do grep -q RESULT "$OUT/case$i.log" 2>/dev/null || echo $i; done | \
  xargs -P "$JOBS" -I{} sh -c "CASE={} EMAX=1 \"$PY\" \"$HERE/G2_q9_planar_sat.py\" 9 16 \"$HERE/profiles_relax17.txt\" PTSOFR -1 $SOLVER 4 > \"$OUT/case{}.log\" 2>&1"
echo "=== finished $(date)"; grep -hoE "RESULT.*: (UN)?SAT" "$OUT"/case*.log | awk '{print $NF}' | sort | uniq -c
