# Numerical checks of paper I, Lemmas 5.1 and 5.2

These are random tests of two lemmas used in the proof of paper I,
Theorem 1.2 (gamma = kappa for n >= 3). They are sanity checks, not proofs.
W(D) denotes {X : det(X + d) != 0 for all d in D}.

* Lemma 5.1 (coincidence lemma). If |D| <= n(q-1), w0 in W(D), d != d' in D and
  (d - d')v = 0 with v != 0, then w0 + u r^T lies in W(D) for u = (w0 + d)v and
  some r != 0; and the transposed statement.
  `check_pair_lemma.py q trials [size]` (n = 3, q prime) plants a pair with a
  singular difference in a random D and tests every instance found. With
  |D| = n(q-1) there are no failures; the control |D| = n(q-1)+1 produces
  failures, as expected.
* Lemma 5.2 (restricted sum lemma). If |D| < (n+1)(q-1), then the sum of
  prod_{d in D} det(X0 + Y + d) over all Y with rows in a fixed 2-dimensional
  row space (or the transposed version) vanishes in F_q; hence W(D) never meets
  such a coset in exactly one matrix.
  `check_sum_lemma.py n q trials [size]` tests all 2-dimensional row spaces and
  cosets through points of W(D); `check_sum_n2.py q trials` tests the whole-space
  sum for n = 2, where the range ends at |D| = 3(q-1) - 1. Controls outside the
  range give nonzero sums.

## Reproduction

```
PYTHON=python3 sh run_all.sh      # a few seconds; output in logs/run_all.log
```

Expected: `failures 0` and `nonzero sums 0` for all in-range sizes, nonzero
counts exactly for the control sizes marked in `run_all.sh` (and, for
`check_sum_n2.py`, the lines marked "outside the range").

Requires Python 3 with numpy (tested: Python 3.14.2, numpy 2.5.5).
