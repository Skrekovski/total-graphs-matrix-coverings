"""Numerical test of Criterion A for n=2.
D subset M_2(F_q), |D| = m <= 2q-2.  For a nonzero column v and a point a in F_q^2 put
   G_{v,a}(u) = prod_{d in D} ((d v - a) wedge u).
Criterion A: if G_{v,a} is not in (u1^q,u2^q) then some X with X v = -a lies in W(D).
(Row version: apply to D^T.)  We verify the implication by brute force and collect statistics."""
import sys, random, itertools
from gf import GF
q = int(sys.argv[1]); m = int(sys.argv[2]); trials = int(sys.argv[3]); seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
F = GF(q); A = F.add; M = F.mul; S = F.sub; N = F.neg
random.seed(seed)
mats = list(itertools.product(range(q), repeat=4))   # (x11,x12,x21,x22)
def det(x): return S[M[x[0]][x[3]]][M[x[1]][x[2]]]
def addm(x, y): return tuple(A[a][b] for a, b in zip(x, y))
def W(D): return [x for x in mats if all(det(addm(x, d)) for d in D)]
projv = [(1, t) for t in range(q)] + [(0, 1)]
def mv(d, v): return (A[M[d[0]][v[0]]][M[d[1]][v[1]]], A[M[d[2]][v[0]]][M[d[3]][v[1]]])
def tr(d): return (d[0], d[2], d[1], d[3])
def fires(D):
    """list of (v,a) for which G_{v,a} not in (u1^q,u2^q)"""
    out = []
    for v in projv:
        P = [mv(d, v) for d in D]
        for a in itertools.product(range(q), repeat=2):
            f = [1]; ok = True
            for p_ in P:
                w = (S[p_[0]][a[0]], S[p_[1]][a[1]])
                if w == (0, 0): ok = False; break
                f = F.polymul(f, [w[0], w[1]])   # w1*u2 - w2*u1 ~ up to sign/monomial relabel: coefficients w0 + w1 t
            if ok and any(f[j] for j in range(max(0, m-q+1), min(q-1, m)+1)): out.append((v, a))
    return out
stats = dict(total=0, Wempty=0, col=0, row=0, either=0, blind=0, viol=0)
def test(D):
    stats['total'] += 1
    w = W(D); ws = set(w)
    fc = fires(D); fr = fires([tr(d) for d in D])
    for (v, a) in fc:
        # need X with X v = -a in W
        if not any(mv(x, v) == (N[a[0]], N[a[1]]) for x in w): stats['viol'] += 1
    for (v, a) in fr:
        if not any(mv(tr(x), v) == (N[a[0]], N[a[1]]) for x in w): stats['viol'] += 1
    if not w: stats['Wempty'] += 1
    if fc: stats['col'] += 1
    if fr: stats['row'] += 1
    if fc or fr: stats['either'] += 1
    if w and not (fc or fr): stats['blind'] += 1; return True
    return False
blind_ex = []
if trials == 0:   # exhaustive with 0 in D
    for rest in itertools.combinations(mats[1:], m-1):
        D = [mats[0]] + list(rest)
        if test(D) and len(blind_ex) < 5: blind_ex.append(D)
else:
    for _ in range(trials):
        D = random.sample(mats, m)
        if test(D) and len(blind_ex) < 5: blind_ex.append(D)
print("q", q, "m", m, stats)
for D in blind_ex: print("  blind example:", D)
