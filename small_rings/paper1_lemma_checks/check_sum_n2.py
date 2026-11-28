r"""Whole-space sum for n = 2:  sum_{X in M_2(F_q)} f_D(X) = 0 in F_q whenever |D| <= 3(q-1)-1
(paper I, Lemma 5.2 with n = 2: |D| < (n+1)(q-1); the range ends exactly there).  q prime.  Usage: python check_sum_n2.py q trials"""
import sys, itertools
import numpy as np
q = int(sys.argv[1]); trials = int(sys.argv[2])
rng = np.random.default_rng(3)
X = np.array(list(itertools.product(range(q), repeat=4)))
def f(D):
    v = np.ones(len(X), dtype=np.int64)
    for d in D:
        v = v * (((X[:,0]+d[0])*(X[:,3]+d[3]) - (X[:,1]+d[1])*(X[:,2]+d[2])) % q) % q
    return v
for m in range(1, 3*(q-1)+2):
    nz = one = 0
    for t in range(trials):
        v = f(rng.integers(0, q, (m,4)))
        nz += v.sum() % q != 0; one += (v != 0).sum() == 1
    print(f"q={q} |D|={m}: nonzero sums {nz}/{trials}, |W|=1 in {one}", "   <-- outside the range" if m >= 3*(q-1) else "")
