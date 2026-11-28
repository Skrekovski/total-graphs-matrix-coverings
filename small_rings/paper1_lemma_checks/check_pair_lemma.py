r"""Numerical test of the coincidence lemma (Lemma P) and of the count of uncovered matrices.

Lemma P (paper I, Lemma 5.1).  D in M_n(F_q), |D| <= n(q-1), w0 in W(D), d != d' in D, v != 0 with (d-d')v = 0.
Then W(D) contains  w0 + u r^T  with  u = (w0+d)v  and some r != 0.
Row version: y != 0 with y^T(d-d') = 0  ==>  W(D) contains w0 + u r^T with r^T = y^T(w0+d), some u != 0.

Test: n = 3, q prime; random D of the given size containing a planted pair with singular
difference (rank 1 or 2).  Control: |D| = n(q-1)+1 (the lemma may fail).
Also prints min |W(D)| over the non-coverings met (Proposition: >= 1 + ceil((q^n-1)/(q^2-1))).
Usage: python check_pair_lemma.py q trials [size]
"""
import sys, itertools
import numpy as np
n = 3; q = int(sys.argv[1]); trials = int(sys.argv[2])
size = int(sys.argv[3]) if len(sys.argv) > 3 else n*(q-1)
rng = np.random.default_rng(7)
def det(M):
    M = M % q
    a,b,c = M[...,0,0],M[...,0,1],M[...,0,2]
    d,e,f = M[...,1,0],M[...,1,1],M[...,1,2]
    g,h,i = M[...,2,0],M[...,2,1],M[...,2,2]
    return (a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)) % q
vecs = np.array([v for v in itertools.product(range(q), repeat=n) if any(v)])
def inW(X, D):
    ok = np.ones(X.shape[0], dtype=bool)
    for d in D: ok &= det(X + d) != 0
    return ok
exhaustive = q**(n*n) <= 70000
if exhaustive:
    idx = np.arange(q**(n*n)); ALL = np.zeros((len(idx), n, n), dtype=np.int64)
    for k in range(n*n): ALL[:, k//n, k%n] = (idx // q**k) % q
tests = fails = 0; minW = None
for t in range(trials):
    D = [rng.integers(0, q, (n,n)) for _ in range(size-1)]
    rk = 1 + t % 2
    Z = sum(np.outer(rng.integers(0,q,n), rng.integers(0,q,n)) for _ in range(rk)) % q
    if det(Z) != 0 or not Z.any(): continue
    D.append((D[0] + Z) % q)
    if exhaustive:
        W = ALL[inW(ALL, D)]
        if len(W): minW = len(W) if minW is None else min(minW, len(W))
    else:
        X = rng.integers(0, q, (300000, n, n)); W = X[inW(X, D)]
    for w0 in W[:5]:
        a = (w0 + D[0]) % q
        for v in vecs:
            if not ((Z @ v) % q).any():                 # v in ker(d'-d)
                u = (a @ v) % q
                X = (w0 + np.einsum('i,rj->rij', u, vecs)) % q
                tests += 1; fails += not inW(X, D).any()
            if not ((v @ Z) % q).any():                 # v^T (d'-d) = 0
                r = (v @ a) % q
                X = (w0 + np.einsum('ui,j->uij', vecs, r)) % q
                tests += 1; fails += not inW(X, D).any()
print(f"q={q} |D|={size}: instances of Lemma P tested {tests}, failures {fails}" +
      (f", min |W| over non-coverings {minW} (bound {1 + -(-(q**n-1)//(q*q-1))})" if exhaustive else ""))
