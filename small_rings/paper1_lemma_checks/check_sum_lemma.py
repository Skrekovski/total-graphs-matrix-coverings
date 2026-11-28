r"""Numerical test of the restricted sum lemma (Lemma S) and the coincidence lemma (Lemma P).

Lemma S (paper I, Lemma 5.2).  D in M_n(F_q), |D| < (n+1)(q-1), X0 any matrix, and
Y running over the matrices whose rows lie in a fixed 2-dimensional row space (or, transposed,
whose columns lie in a fixed 2-dimensional column space).  Then  sum_{Y : Y|K = 0} f_D(X0+Y) = 0  in F_q, where
f_D(X) = prod_{d in D} det(X+d).  Hence no coset X0 + {Y : Y|K = 0} meets W(D) in
exactly one matrix.  (Also the transposed statement.)

We test: (n,q) = (3,2), (3,3), (3,5 sampled cosets), (4,2); random D (default size n(q-1),
any size < (n+1)(q-1) is in range), all 2-dimensional row spaces, all cosets through points of W
(and random cosets), exact sum in F_q.  Control: |D| = (n+1)(q-1), outside the range, where
nonzero sums occur.   q prime.   Usage: python check_sum_lemma.py n q trials [size]
"""
import sys, itertools, random
import numpy as np
n = int(sys.argv[1]); q = int(sys.argv[2]); trials = int(sys.argv[3])
size = int(sys.argv[4]) if len(sys.argv) > 4 else n*(q-1)
random.seed(1); np.random.seed(1)
def det(M):
    M = M % q
    if n == 3:
        a,b,c = M[...,0,0],M[...,0,1],M[...,0,2]
        d,e,f = M[...,1,0],M[...,1,1],M[...,1,2]
        g,h,i = M[...,2,0],M[...,2,1],M[...,2,2]
        return (a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)) % q
    # n == 4: Laplace along first row
    def d3(A):
        a,b,c = A[...,0,0],A[...,0,1],A[...,0,2]
        d,e,f = A[...,1,0],A[...,1,1],A[...,1,2]
        g,h,i = A[...,2,0],A[...,2,1],A[...,2,2]
        return (a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g))
    tot = 0
    for j in range(4):
        cols = [c for c in range(4) if c != j]
        tot = tot + ((-1)**j) * M[...,0,j] * d3(M[...,1:,:][...,cols])
    return tot % q
vecs = [np.array(v) for v in itertools.product(range(q), repeat=n)]
def rowspaces_codim2():
    """all j=2 dimensional row spaces, given by a 2 x n matrix P of rank 2 (one per space)"""
    seen = set(); out = []
    for a in vecs:
        for b in vecs:
            sp = frozenset(tuple((x*a+y*b) % q) for x in range(q) for y in range(q))
            if len(sp) == q*q and sp not in seen:
                seen.add(sp); out.append(np.array([a,b]))
    return out
Ps = rowspaces_codim2()
# all Y' in M_{n x 2}
Yp = np.array(list(itertools.product(range(q), repeat=2*n))).reshape(-1, n, 2)
def fD(X, D):
    v = np.ones(X.shape[0], dtype=np.int64)
    for d in D: v = (v * det(X + d)) % q
    return v
bad = 0; tested = 0; single = 0
for t in range(trials):
    D = [np.random.randint(0, q, (n,n)) for _ in range(size)]
    # find points of W by sampling / exhaustively for small cases
    if q**(n*n) <= 70000:
        idx = np.arange(q**(n*n))
        ALL = np.zeros((len(idx), n, n), dtype=np.int64)
        for k in range(n*n): ALL[:, k//n, k%n] = (idx // q**k) % q
        W = ALL[fD(ALL, D) != 0]
        starts = [W[i] for i in np.random.permutation(len(W))[:6]] + [np.random.randint(0,q,(n,n)) for _ in range(3)]
    else:
        X = np.random.randint(0, q, (200000, n, n))
        W = X[fD(X, D) != 0]
        starts = [W[i] for i in range(min(4, len(W)))] + [np.random.randint(0,q,(n,n))]
    for X0 in starts:
        for P in Ps:
            for transpose in (False, True):
                Y = np.einsum('aij,jk->aik', Yp, P) % q        # Y = Y'P : row space inside rowspace(P)
                if transpose: Y = Y.transpose(0,2,1)
                vals = fD(X0 + Y, D)
                tested += 1
                if vals.sum() % q != 0: bad += 1
                if (vals != 0).sum() == 1: single += 1
print(f"n={n} q={q} |D|={size}: cosets tested {tested}, nonzero sums {bad}, cosets meeting W in exactly one point {single}")
