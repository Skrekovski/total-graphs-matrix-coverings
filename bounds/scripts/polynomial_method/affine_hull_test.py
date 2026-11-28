"""Dead-end test: is there a D-independent linear functional lambda on functions M_2(F_p) -> F_p with
lambda(f_D) != 0 for all |D| = m?  A sufficient obstruction: 0 lies in the affine hull of {f_D},
i.e. rank(span{f_D}) == rank(span{f_D - f_D1}).  (Also prints dim span{f_D : |D| = m} / p^4.)"""
import sys, random, itertools
import numpy as np
def rank_mod(A, p):
    A = A.copy() % p; r = 0; rows, cols = A.shape
    for c in range(cols):
        piv = np.nonzero(A[r:, c])[0]
        if len(piv) == 0: continue
        i = r + piv[0]; A[[r, i]] = A[[i, r]]
        A[r] = (A[r] * pow(int(A[r, c]), -1, p)) % p
        nz = np.nonzero(A[:, c])[0]; nz = nz[nz != r]
        A[nz] = (A[nz] - np.outer(A[nz, c], A[r])) % p
        r += 1
        if r == rows: break
    return r
for p, ms, samples in ((2, (1, 2), 300), (3, (2, 3, 4), 1500), (5, (4, 5, 6, 8), 1500)):
    random.seed(3)
    xs = np.arange(p); X = [g.ravel() for g in np.meshgrid(xs, xs, xs, xs, indexing='ij')]
    for m in ms:
        rows = []
        for _ in range(samples):
            f = np.ones(p**4, dtype=np.int64)
            for _ in range(m):
                d = [random.randrange(p) for _ in range(4)]
                f = (f * ((X[0]+d[0])*(X[3]+d[3]) - (X[1]+d[1])*(X[2]+d[2]))) % p
            rows.append(f)
        A = np.array(rows)
        r1 = rank_mod(A, p); r2 = rank_mod(A[1:] - A[0], p)
        print("p=%d m=%d: dim span{f_D} >= %d of %d ; rank of differences %d  => 0 %s affine hull (sampled)" % (p, m, r1, p**4, r2, "IN" if r1 == r2 else "not shown in"), flush=True)
