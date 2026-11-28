"""Prime p. Exhaustive DFS over multisets P of m points (alpha,beta) of AG(2,p):
F_P = prod (x0 + alpha x1 + beta x2).  Report all P with F_P in J=(x0^p,x1^p,x2^p),
classified by multiplicity pattern.  (For prime p this is equivalent to P being 'bad'.)"""
import sys, collections
import numpy as np
p = int(sys.argv[1]); m = int(sys.argv[2])
pts = [(a, b) for a in range(p) for b in range(p)]
def mul(A, a, b):
    B = np.zeros_like(A)
    B[1:, :, :] += A[:-1, :, :]
    if a: B[:, 1:, :] += a*A[:, :-1, :]
    if b: B[:, :, 1:] += b*A[:, :, :-1]
    B %= p
    return B
cnt = collections.Counter(); ex = {}; leaves = 0
def dfs(start, depth, A, chosen):
    global leaves
    if depth == m:
        leaves += 1
        if not A.any():
            mult = tuple(sorted(collections.Counter(chosen).values(), reverse=True))
            cnt[mult] += 1; ex.setdefault(mult, [pts[i] for i in chosen])
        return
    for i in range(start, p*p):
        dfs(i, depth+1, mul(A, *pts[i]), chosen+[i])
A0 = np.zeros((p, p, p), dtype=np.int64); A0[0, 0, 0] = 1
# symmetry: translations act transitively on points, so fix the first (smallest-index) point? Not valid for multisets
dfs(0, 0, A0, [])
print("p", p, "m", m, "multisets", leaves, "in J:", sum(cnt.values()))
for k in sorted(cnt): print("  mult pattern", k, cnt[k], "e.g.", ex[k])
