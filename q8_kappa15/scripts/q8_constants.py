#!/usr/bin/env python3
"""Re-verification of the finite arithmetic in the proof of kappa(M_2(F_8)) = 15
(note/kappa_M2_F8.tex).  Pure Python 3, exact rational arithmetic (fractions).

Checks
  [1] the blocking set B_0 of PG(2,8): 13 points, blocking, line-free, minimal,
      intersection numbers {1,3,5}, number of tangents through each point;
  [2] the transversal numbers of PG(3,8) used in Step 1 (brute force over all 4745 lines);
  [3] the identity (count8):  sum_u f(i(u)) = -600 + sum_v b(N(v)) + 384 (T_pt + T_pl),
      as an algebraic identity in the parameters N(v), t_c, t_p, t_cp (random exact tests);
  [4] the refund identities 2 Lambda_1 - Lambda_2 and Lambda_1 + Lambda_2 - Lambda_3;
  [5] Step 2: for 1 <= i <= 15, eps in {0,1}, the maximal admissible total claim is <= f(i),
      with the list of equality cases;
  [6] Step 3: the star/plane constants 472, 44, -88/3, 18 + 15N/2 and the refund shares Z_d(N);
  [7] Step 4: the two tables of maximal corrected member costs and the final contradiction.

Usage:  python3 q8_constants.py          (runtime a few seconds)
"""
from fractions import Fraction as Fr
from itertools import product, combinations
from math import comb
import random

ok = True
def check(cond, msg):
    global ok
    print(("  ok   " if cond else "  FAIL ") + msg)
    ok = ok and cond

# ---------------------------------------------------------------- GF(8) = F_2[x]/(x^3+x+1)
def gmul(a, b):
    r = 0
    for i in range(3):
        if (b >> i) & 1:
            r ^= a << i
    for d in (4, 3):
        if (r >> d) & 1:
            r ^= 0b1011 << (d - 3)
    return r
INV = {a: next(b for b in range(1, 8) if gmul(a, b) == 1) for a in range(1, 8)}
def normalise(v):
    for c in v:
        if c:
            ic = INV[c]
            return tuple(gmul(ic, x) for x in v)
    raise ValueError
def tr(t):
    return t ^ gmul(t, t) ^ gmul(gmul(t, t), gmul(t, t))

# ---------------------------------------------------------------- [1] B_0 in PG(2,8)
print("[1] the blocking set B_0 of PG(2,8)")
P2 = sorted({normalise(v) for v in product(range(8), repeat=3) if any(v)})
L2 = P2  # lines [a,b,c] (dual coordinates)
def on(l, P):
    return gmul(l[0], P[0]) ^ gmul(l[1], P[1]) ^ gmul(l[2], P[2]) == 0
lines = [frozenset(P for P in P2 if on(l, P)) for l in L2]
B0 = {normalise((t, tr(t), 1)) for t in range(8)} | {normalise((t, tr(t), 0)) for t in range(1, 8)}
check(len(P2) == 73 and all(len(l) == 9 for l in lines), "PG(2,8) has 73 points and lines of size 9")
check(len(B0) == 13, "|B_0| = 13")
inter = [len(l & B0) for l in lines]
check(min(inter) >= 1, "B_0 meets every line (blocking)")
check(max(inter) < 9, "B_0 contains no line (nontrivial)")
check(set(inter) == {1, 3, 5}, "intersection numbers are exactly {1,3,5}")
tang = {P: sum(1 for l in lines if l & B0 == {P}) for P in B0}
check(all(tang[P] >= 1 for P in B0), "every point of B_0 lies on a tangent (B_0 is minimal)")
print("       tangents per point:", sorted(tang.values()),
      "; 5-secants:", sum(1 for x in inter if x == 5))
check(all(t >= 4 for t in tang.values()), "every point of B_0 lies on at least 4 tangents (cf. (B8b))")

# ---------------------------------------------------------------- [2] transversal numbers in PG(3,8)
print("[2] transversal numbers in PG(3,8)")
P3 = sorted({normalise(v) for v in product(range(8), repeat=4) if any(v)})
pidx = {P: i for i, P in enumerate(P3)}
def vadd(u, v): return tuple(a ^ b for a, b in zip(u, v))
def smul(c, v): return tuple(gmul(c, a) for a in v)
seen = set(); L3 = []
for i in range(len(P3)):
    for j in range(i + 1, len(P3)):
        u, v = P3[i], P3[j]
        pts = frozenset([pidx[u]] + [pidx[normalise(vadd(smul(c, u), v))] for c in range(8)])
        if pts not in seen:
            seen.add(pts); L3.append(pts)
check(len(P3) == 585 and len(L3) == 4745, "PG(3,8): 585 points, 4745 lines")
Lset = L3
def meets(a, b): return bool(a & b)
l0 = Lset[0]
check(sum(1 for l in Lset if l != l0 and meets(l, l0)) == 648, "a line meets 648 other lines")
def transversals(cfg):
    return sum(1 for l in Lset if l not in cfg and all(meets(l, c) for c in cfg))
random.seed(1)
def pick(pred, k):
    while True:
        cfg = random.sample(Lset, k)
        if pred(cfg): return cfg
def npairs(cfg): return sum(1 for a, b in combinations(cfg, 2) if meets(a, b))
def coplanar3(cfg):
    a, b, c = cfg
    if not meets(a, b): return False
    plane = set()
    A = [P3[i] for i in a]; B = [P3[i] for i in b]
    for x in A:
        for y in B:
            if x == y:
                continue
            for s in range(8):
                plane.add(pidx[normalise(vadd(smul(s, x), y))])
            plane.add(pidx[x])
    return set(c) <= plane
def concurrent3(cfg): return bool(cfg[0] & cfg[1] & cfg[2])
res = {}
for _ in range(3):
    res.setdefault("skew pair", set()).add(transversals(pick(lambda c: npairs(c) == 0, 2)))
    res.setdefault("intersecting pair", set()).add(transversals(pick(lambda c: npairs(c) == 1, 2)))
    for k in (0, 1, 2):
        res.setdefault("triple, %d intersecting pairs" % k, set()).add(transversals(pick(lambda c, k=k: npairs(c) == k, 3)))
expect = {"skew pair": 81, "intersecting pair": 135, "triple, 0 intersecting pairs": 9,
          "triple, 1 intersecting pairs": 17, "triple, 2 intersecting pairs": 16}
for key, val in expect.items():
    check(res[key] == {val}, "%s: %d common transversals" % (key, val))
# pairwise intersecting triples: build them explicitly
Y = 0
throughY = [l for l in Lset if Y in l]
def find_triple(kind):
    for _ in range(100000):
        a, b, c = random.sample(throughY, 3)
        if kind == "concurrent" and not coplanar3([a, b, c]): return [a, b, c]
        if kind == "pencil" and coplanar3([a, b, c]): return [a, b, c]
    raise RuntimeError
def find_coplanar_nonconcurrent():
    a, b = random.sample(throughY, 2)
    plane = set()
    A = [P3[i] for i in a]; B = [P3[i] for i in b]
    for x in A:
        for y in B:
            if x != y:
                for s in range(8): plane.add(pidx[normalise(vadd(smul(s, x), y))])
    for l in Lset:
        if l <= plane and Y not in l: return [a, b, l]
check(transversals(find_triple("concurrent")) == 70, "three concurrent, non-coplanar lines: 70")
check(transversals(find_coplanar_nonconcurrent()) == 70, "three coplanar, non-concurrent lines: 70")
check(transversals(find_triple("pencil")) == 134, "three lines of a pencil: 134")

# ---------------------------------------------------------------- [3] the identity (count8)
print("[3] the identity (count8)")
def bN(N): return 30 * N - 22 * N * (N - 1) - N * (N - 1) * (N - 2)
def lhs(Ns, tc, tp, tcp):
    J = Fr(sum(Ns), 2)
    S0 = 4745 - 15
    S1 = 15 * 648 - 2 * J
    S2 = 81 * (15 * 14 - 2 * J) + 135 * 2 * J - sum(N * (N - 1) for N in Ns)
    t3 = tc + tp + tcp
    t2 = sum(comb(N, 2) for N in Ns) - 3 * t3
    t1 = 13 * J - 2 * t2 - 3 * t3
    t0 = comb(15, 3) - t1 - t2 - t3
    S3 = 6 * (9 * t0 + 17 * t1 + 16 * t2 + 70 * (tc + tp) + 134 * tcp) - sum(N * (N - 1) * (N - 2) for N in Ns)
    return S3 - 5 * S2 + 12 * S1 - 12 * S0
def rhs(Ns, tc, tp, tcp):
    return -600 + sum(bN(N) for N in Ns) + 384 * ((tc + tcp) + (tp + tcp))
check(15 * 14 * 13 * 9 - 5 * 15 * 14 * 81 + 12 * (15 * 648 + 15 - 4745) == -600, "the constant -600")
good = all(lhs(Ns, tc, tp, tcp) == rhs(Ns, tc, tp, tcp)
           for _ in range(2000)
           for Ns in [[random.randint(0, 13) for _ in range(14)]]
           for tc, tp, tcp in [(random.randint(0, 30), random.randint(0, 30), random.randint(0, 30))])
check(good, "S_3-5S_2+12S_1-12S_0 = -600 + sum b(N(v)) + 384(T_pt+T_pl) (2000 random parameter sets)")
check(all((i - 1) * (i - 3) * (i - 4) == i * (i - 1) * (i - 2) - 5 * i * (i - 1) + 12 * i - 12 for i in range(-5, 30)),
      "f(i) = (i)_3 - 5(i)_2 + 12 i - 12")
check(all((i - 1) * (i - 3) * (i - 4) >= 0 for i in range(1, 100)), "f(i) >= 0 for integers i >= 1")

# ---------------------------------------------------------------- [4] refunds
print("[4] claims and refunds")
def f(i): return (i - 1) * (i - 3) * (i - 4)
def P(i, e): return Fr(5, 2) * (i - 3) * (i - 4) + 2 * e * (i - 4)
def H(i): return Fr(15, 2) * (i - 4)
V = {1: lambda i: Fr(10 * i - 41, 3), 2: lambda i: Fr(4 * i - 20), 3: lambda i: Fr(0)}
Lam = {d: (lambda i, d=d: H(i) - V[d](i)) for d in (1, 2, 3)}
check(all(2 * Lam[1](i) - Lam[2](i) == Fr(29 * i - 136, 6) for i in range(30)), "2 Lambda_1 - Lambda_2 = (29i-136)/6")
check(all(Lam[1](i) + Lam[2](i) - Lam[3](i) == Fr(i + 22, 6) for i in range(30)), "Lambda_1 + Lambda_2 - Lambda_3 = (i+22)/6")
check(all(2 * Lam[1](i) - Lam[2](i) >= 0 for i in range(7, 16)), "2 Lambda_1 - Lambda_2 >= 0 for i >= 7")
check(all(Lam[1](i) + Lam[2](i) - Lam[3](i) >= 0 for i in range(6, 16)), "Lambda_1 + Lambda_2 - Lambda_3 >= 0 for i >= 6")

# ---------------------------------------------------------------- [5] Step 2
print("[5] Step 2: maximal total claim versus f(i)")
eq = []; viol = []; nonpos_small = True
for i in range(1, 16):
    for e in (0, 1):
        T = i - e
        best = Fr(0)
        for a in range(T // 3 + 1):
            for h in range((T - 3 * a) // 3 + 1):
                for r in range((T - 3 * a - 3 * h) // 2 + 1):
                    if r > 0 and T < 5: continue
                    for s in range(T - 3 * a - 3 * h - 2 * r + 1):
                        if s > 0 and T < 4: continue
                        if r + 2 * s > 3 * a: continue
                        c = a * P(i, e) + h * H(i) + r * V[1](i) + s * V[2](i)
                        if i <= 4 and (a, h, r, s) != (0, 0, 0, 0) and c > 0: nonpos_small = False
                        best = max(best, c)
        if best > f(i): viol.append((i, e, best, f(i)))
        if best == f(i) and best > 0: eq.append((i, e, best))
check(not viol, "total claim <= f(i) for all 1<=i<=15, eps in {0,1}" + ("" if not viol else " violations: %s" % viol))
check(nonpos_small, "for i <= 4 every admissible claim is nonpositive")
print("       equality cases with positive claim (i, eps, value):", [(i, e, int(v)) for i, e, v in eq])
check([(i, e) for i, e, _ in eq] == [(5, 0), (6, 0), (7, 1)], "equality exactly at (5,0),(6,0),(7,1) with values 8, 30, 72")

# ---------------------------------------------------------------- [6] Step 3
print("[6] Step 3: constants and refund shares")
star = 12 * 11 + 8 * 6
check(Fr(5, 2) * star + 2 * 11 == 472, "total claim of a triple point: (5/2)(12*11+8*6) + 2*11 = 472")
check(Fr(384 - 472, 3) == Fr(-88, 3), "per-member share of a triple point: (384-472)/3 = -88/3")
check(Fr(384 - Fr(15, 2) * 44, 3) == 18, "per-member share of a triple plane: (384 - (15/2)*44)/3 = 18 (+ 15N/2)")
def coeffs(d):  # Lambda_d(i) = r0 + r1 i
    r0 = Lam[d](0); r1 = Lam[d](1) - r0
    assert all(Lam[d](i) == r0 + r1 * i for i in range(20))
    return r0, r1
def Zshare(d, N):
    r0, r1 = coeffs(d)
    return ((9 - d) * (r0 + r1 * (6 - d)) + r1 * (9 + d)) / d - r1 * (N + d - 5)
Zc = {1: lambda N: Fr(566 - 25 * N, 6), 2: lambda N: Fr(175 - 14 * N, 4), 3: lambda N: 30 - Fr(15 * N, 2)}
for d in (1, 2, 3):
    check(all(Zshare(d, N) == Zc[d](N) for N in range(0, 20)), "Z_%d(N) closed form" % d)

# ---------------------------------------------------------------- [7] Step 4
print("[7] Step 4: maximal corrected member cost")
def cost(N, p, l, X):
    c = bN(N) + p * (Fr(-88, 3) + Fr(5, 2) * (N - 2) * (N - 3)) + l * (18 + Fr(15 * N, 2))
    c += sum(Zc[x + 1](N) for row in X for x in row)
    return c + 48 * (p - l)
def admissible(N, p, l):
    for flat in product(range(3), repeat=p * l):
        X = [flat[j * l:(j + 1) * l] for j in range(p)]
        if any(sum(row) > 2 for row in X): continue
        if any(sum(X[j][k] for j in range(p)) > 2 for k in range(l)): continue
        if sum(flat) < 2 * p + 2 * l - N: continue
        yield X
table_text = {2: {(0, 0): Fr(16), (0, 1): Fr(1), (1, 0): Fr(104, 3), (1, 1): Fr(104, 3)},
              4: {(0, 0): Fr(-168), (0, 1): Fr(-168), (0, 2): Fr(-168),
                  (1, 0): Fr(-433, 3), (1, 1): Fr(-200, 3), (1, 2): Fr(-200, 3),
                  (2, 0): Fr(-362, 3), (2, 1): Fr(-43), (2, 2): Fr(104, 3)}}
overall = Fr(-10**9)
for N in (2, 4):
    for p in range(N // 2 + 1):
        for l in range(N // 2 + 1):
            vals = [cost(N, p, l, X) for X in admissible(N, p, l)]
            mx = max(vals) if vals else None
            print("       N=%d p=%d l=%d: max corrected cost %s (text: %s)" % (N, p, l, mx, table_text[N][(p, l)]))
            check(mx == table_text[N][(p, l)], "table entry N=%d, p=%d, l=%d" % (N, p, l))
            overall = max(overall, mx)
check(max(bN(N) for N in range(0, 14)) == 30, "members with p=l=0: corrected cost b(N) <= 30")
overall = max(overall, Fr(30))
check(overall == Fr(104, 3), "every corrected member cost is at most 104/3")
check(-600 + 14 * Fr(104, 3) == Fr(-344, 3), "-600 + 14*104/3 = -344/3 < 0")

print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
