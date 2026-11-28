#!/usr/bin/env python3
"""Brute force: kappa(M_2(F_2)) = 3 and kappa(M_3(F_2)) = 4.

Matrices are n*n bit masks (row-major), addition is XOR.  D covers if every X
has d in D with X + d singular.  Translating a member to 0 is harmless
(D covers iff D + c covers), so it suffices to test all sets {0} u S with
|S| = n - 1 (no covering with n members) and to exhibit the canonical covering
{0, E_11, ..., E_1n} with n + 1 members.  In characteristic 2, gamma = kappa,
and the canonical set is a total dominating set, so gamma = gamma_t = n + 1 too.
usage: python3 bruteforce_n23.py
"""
from functools import reduce
from itertools import combinations, permutations
from operator import or_

for n in (2, 3):
    N = 1 << (n * n)
    masks = [sum(1 << (n * i + p[i]) for i in range(n)) for p in permutations(range(n))]
    det = [sum((x & m) == m for m in masks) % 2 for x in range(N)]  # Leibniz formula mod 2
    ball = [sum(1 << x for x in range(N) if not det[x ^ d]) for d in range(N)]
    full = (1 << N) - 1
    bad = sum(1 for S in combinations(range(1, N), n - 1)
              if reduce(or_, (ball[s] for s in S), ball[0]) == full)
    canonical = [0] + [1 << j for j in range(n)]          # 0 and E_11, ..., E_1n
    cov = 0
    for d in canonical:
        cov |= ball[d]
    total = all(any(d != x and not det[x ^ d] for d in canonical) for x in range(N))
    print(f"n={n}: coverings with {n} members containing 0: {bad}; "
          f"canonical {n+1}-set covers: {cov == full}; total dominating: {total}")
    assert bad == 0 and cov == full and total
print(f"kappa(M_2(F_2)) = 3, kappa(M_3(F_2)) = 4: OK")
