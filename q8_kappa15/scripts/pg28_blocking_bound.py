#!/usr/bin/env python3
"""b(8) >= 13: PG(2,8) has no nontrivial blocking set with at most 12 points.

Optional computational confirmation of the value b(8) = 13 (it is also known from the
literature; see the note).  Requires python-sat.

Model.  Suppose B is a nontrivial blocking set (meets every line, contains no line) with
|B| <= 12.  Replacing B by a minimal blocking subset (still line-free), we may assume that every
point of B lies on a tangent (a line meeting B only in that point).  If l is a line and
P in l \\ B (exists since l is not contained in B), the other 8 lines through P meet B outside l,
so |B cap l| <= 12 - 8 = 4.  PGL(3,8) is transitive on flags, so we may fix a point P0 of B and a
tangent l0 at P0.  Moreover (Blokhuis and Brouwer, Bull. London Math. Soc. 18 (1986) 132-134)
every point of a minimal blocking set B of PG(2,q) with |B| <= 2q lies on at least 2q+1-|B| tangents;
this constraint (>= 5 tangents for |B| = 12) is added unless the option "plain" is given (the plain
model is also correct but much slower).  The SAT instance (variables: points of B; auxiliary: tangent indicators) asks for
  |B| <= 12,  1 <= |B cap l| <= 4 (in general: bound-8) for every line l,  every point of B on some tangent,
  P0 in B and l0 a tangent at P0.
Expected output: UNSAT (well under a minute).  As a positive control the same model with the
bound 13 is satisfiable (B_0 of the note is such a set).

Usage:  python3 pg28_blocking_bound.py [bound=12] [plain]
"""
import sys, time
from itertools import product
from pysat.solvers import Cadical153
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool

bound = int(sys.argv[1]) if len(sys.argv) > 1 else 12

def gmul(a, b):
    r = 0
    for i in range(3):
        if (b >> i) & 1: r ^= a << i
    for d in (4, 3):
        if (r >> d) & 1: r ^= 0b1011 << (d - 3)
    return r
INV = {a: next(b for b in range(1, 8) if gmul(a, b) == 1) for a in range(1, 8)}
def normalise(v):
    for c in v:
        if c:
            return tuple(gmul(INV[c], x) for x in v)
pts = sorted({normalise(v) for v in product(range(8), repeat=3) if any(v)})
lines = [[i for i, P in enumerate(pts) if gmul(l[0], P[0]) ^ gmul(l[1], P[1]) ^ gmul(l[2], P[2]) == 0] for l in pts]
assert len(pts) == 73 and all(len(l) == 9 for l in lines)

pool = IDPool()
x = [pool.id(('x', i)) for i in range(73)]
cl = []
# tangent indicator t[i,l] <-> x_i and no other point of l in B
t = {}
for li, l in enumerate(lines):
    for i in l:
        v = pool.id(('t', i, li)); t[(i, li)] = v
        cl.append([-v, x[i]])
        for j in l:
            if j != i: cl.append([-v, -x[j]])
        cl.append([v, -x[i]] + [x[j] for j in l if j != i])
for li, l in enumerate(lines):
    cl.append([x[i] for i in l])                                  # blocking
    enc = CardEnc.atmost([x[i] for i in l], bound=bound - 8, vpool=pool, encoding=EncType.seqcounter)
    cl += enc.clauses                                             # at most bound-8 points per line
plain = 'plain' in sys.argv[2:]
for i in range(73):
    ts = [t[(i, li)] for li, l in enumerate(lines) if i in l]
    cl.append([-x[i]] + ts)                                       # a tangent at each point
    if not plain:                                                 # Blokhuis-Brouwer: >= 2q+1-|B| tangents
        enc = CardEnc.atleast(ts, bound=17 - bound, vpool=pool, encoding=EncType.seqcounter)
        cl += [c + [-x[i]] for c in enc.clauses]
enc = CardEnc.atmost(x, bound=bound, vpool=pool, encoding=EncType.seqcounter)
cl += enc.clauses
P0 = 0; l0 = next(li for li, l in enumerate(lines) if P0 in l)
cl.append([t[(P0, l0)]])
s = Cadical153(bootstrap_with=cl)
t0 = time.time(); r = s.solve(); dt = time.time() - t0
print("PG(2,8), nontrivial blocking set with at most %d points (normalised): %s (%.1fs)" % (bound, "SAT" if r else "UNSAT", dt))
if r:
    B = [pts[i] for i in range(73) if s.get_model()[x[i] - 1] > 0]
    assert all(any(pts[i] in B for i in l) for l in lines)
    print("  example with", len(B), "points:", B)
