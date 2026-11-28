#!/bin/sh
# Quick numerical checks of paper I, Lemmas 5.1 and 5.2 (total runtime a few seconds).
PY=${PYTHON:-python3}
cd "$(dirname "$0")"
$PY check_pair_lemma.py 3 40          # in range |D| = 6: expect 0 failures
$PY check_pair_lemma.py 3 40 7        # control |D| = 7 = n(q-1)+1: failures expected
$PY check_sum_lemma.py 3 2 20         # n=3, q=2, |D| = 3
$PY check_sum_lemma.py 3 3 4          # n=3, q=3, |D| = 6
$PY check_sum_lemma.py 3 3 4 7        # n=3, q=3, |D| = 7 < (n+1)(q-1) = 8
$PY check_sum_lemma.py 3 3 4 8        # control |D| = 8: nonzero sums expected
$PY check_sum_n2.py 3 200             # n=2: in range for |D| <= 5
$PY check_sum_n2.py 5 100             # n=2: in range for |D| <= 11
