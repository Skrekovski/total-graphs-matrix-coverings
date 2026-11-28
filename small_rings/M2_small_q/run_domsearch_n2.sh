#!/bin/sh
# Exact gamma and kappa of tau(M_2(F_q)), q = 2,3,4,5, with the exhaustive search
# program ../M3_F3/domination_check/domsearch.c (generic in n and q).
#   Part B, m members: is there a covering (W(D) empty) with m members?  -> kappa
#   Part A, m members: is there a dominating set with W(D) nonempty?      -> only odd q
# gamma = min(least m in Part A, kappa).
# usage: sh run_domsearch_n2.sh [build_dir]     (default build dir: ./build)
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
BUILD=${1:-$HERE/build}
mkdir -p "$BUILD"
cc -O3 -o "$BUILD/domsearch" "$HERE/../M3_F3/domination_check/domsearch.c"
# on macOS a freshly built binary may need an ad-hoc signature
command -v codesign >/dev/null 2>&1 && codesign -f -s - "$BUILD/domsearch" >/dev/null 2>&1 || true
for q in 2 3 4 5; do
  for part in B A; do
    if [ $part = A ] && [ $((q % 2)) -eq 0 ]; then continue; fi
    m=1
    while [ $m -le $((2 * q)) ]; do
      out=$(STOP=1 "$BUILD/domsearch" 2 $q $m $part | grep -E "RESULT|STOP" | tail -1)
      case "$out" in
        *STOP*) echo "q=$q part=$part: least m with a solution = $m   (m=$((m-1)): none)"; break;;
      esac
      m=$((m + 1))
    done
  done
done
