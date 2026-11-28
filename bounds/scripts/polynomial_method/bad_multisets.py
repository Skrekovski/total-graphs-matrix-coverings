"""Enumerate 'bad' multisets P of m points of AG(2,q):
P is GOOD if there is a point a such that G_a(u) = prod_{P}( (a-P) wedge u ) is not in (u1^q,u2^q),
i.e. some coefficient c_j(a), m-q+1 <= j <= q-1, of prod_i((a1-x_i)+t(a2-y_i)) is nonzero."""
import sys, itertools, collections
from gf import GF
q = int(sys.argv[1]); m = int(sys.argv[2])
F = GF(q); pts = [(x, y) for x in range(q) for y in range(q)]
def is_bad(P):
    for a in pts:
        f = [1]
        ok = True
        for (x, y) in P:
            l = [F.sub[a[0]][x], F.sub[a[1]][y]]
            if l == [0, 0]: ok = False; break
            f = F.polymul(f, l)
        if not ok: continue
        if any(f[j] for j in range(max(0, m-q+1), min(q-1, m)+1)): return False
    return True
cnt = collections.Counter(); tot = 0; ex = {}
for P in itertools.combinations_with_replacement(range(q*q), m):
    tot += 1
    PP = [pts[i] for i in P]
    if is_bad(PP):
        mult = tuple(sorted(collections.Counter(P).values(), reverse=True))
        cnt[mult] += 1; ex.setdefault(mult, PP)
print("q", q, "m", m, "multisets", tot, "bad", sum(cnt.values()))
for k in sorted(cnt): print("  mult pattern", k, cnt[k], "e.g.", ex[k])
