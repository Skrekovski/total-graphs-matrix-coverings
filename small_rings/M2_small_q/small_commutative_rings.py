#!/usr/bin/env python3
"""Brute-force gamma, kappa, gamma_t of the total graph for two commutative rings
of order 9 (paper I, Example 3.6 and Theorem 3.3):
  Z/9Z (local, J != 0):  gamma = kappa = 3, gamma_t = 4;
  F_3 x F_3 (nonlocal):  gamma = 2, kappa = gamma_t = 3.
x ~ y (x != y) iff x + y is a zero-divisor (a nonunit, including 0).
usage: python3 small_commutative_rings.py
"""
from itertools import combinations, product


def parameters(V, plus, is_zd, name):
    n = len(V)
    H = [[i != j and is_zd(plus(a, b)) for j, b in enumerate(V)] for i, a in enumerate(V)]
    K = [[is_zd(plus(a, b)) for b in V] for a in V]
    vals = {}
    for k in range(1, n + 1):
        for ids in combinations(range(n), k):
            if 'gamma' not in vals and all(i in ids or any(H[i][j] for j in ids) for i in range(n)):
                vals['gamma'] = k
            if 'kappa' not in vals and all(any(K[i][j] for j in ids) for i in range(n)):
                vals['kappa'] = k
            if 'gamma_t' not in vals and all(any(H[i][j] for j in ids) for i in range(n)):
                vals['gamma_t'] = k
        if len(vals) == 3:
            break
    print(f"{name}: gamma={vals['gamma']} kappa={vals['kappa']} gamma_t={vals['gamma_t']}")
    return vals


R9 = parameters(list(range(9)), lambda a, b: (a + b) % 9, lambda x: x % 3 == 0, 'Z/9Z (local)')
R33 = parameters(list(product(range(3), repeat=2)),
                 lambda a, b: ((a[0] + b[0]) % 3, (a[1] + b[1]) % 3), lambda x: 0 in x,
                 'F_3 x F_3 (nonlocal)')
assert (R9['gamma'], R9['kappa'], R9['gamma_t']) == (3, 3, 4)
assert (R33['gamma'], R33['kappa'], R33['gamma_t']) == (2, 3, 3)
print("OK")
