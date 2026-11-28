"""q = 4: all multisets P of m <= 6 points of AG(2,4) that are line-bad (prod((P-a) wedge u) in (u1^4,u2^4) for
all a) AND light (every affine line carries at most m-4 points of P, with multiplicity)."""
import itertools, collections
from gf import GF
q = 4; F = GF(q); pts = [(x, y) for x in range(q) for y in range(q)]
lines = []
for (dx, dy) in [(1, t) for t in range(q)] + [(0, 1)]:
    for c in range(q):
        lines.append([i for i, (x, y) in enumerate(pts) if F.sub[F.mul[dx][y]][F.mul[dy][x]] == c])
def is_bad(P, m):
    for a in pts:
        f = [1]; ok = True
        for (x, y) in P:
            l = [F.sub[a[0]][x], F.sub[a[1]][y]]
            if l == [0, 0]: ok = False; break
            f = F.polymul(f, l)
        if ok and any(f[j] for j in range(max(0, m-q+1), min(q-1, m)+1)): return False
    return True
for m in (4, 5, 6):
    res = collections.Counter()
    for idx in itertools.combinations_with_replacement(range(16), m):
        c = collections.Counter(idx)
        if max(sum(c[i] for i in L) for L in lines) > m-q: continue
        if is_bad([pts[i] for i in idx], m):
            S = set(idx); arc = all(len(S & set(L)) <= 2 for L in lines)
            res[(tuple(sorted(c.values(), reverse=True)), "arc (no 3 collinear)" if arc else "not an arc")] += 1
    print("q=4 m=%d light line-bad multisets:" % m, dict(res))
