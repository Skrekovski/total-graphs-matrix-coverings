# Plain brute force: domination number of tau(M_2(F_q)) for q = 2, 3 (prime q only).
# x ~ y iff x != y and det(x+y) = 0 mod q.  D dominates iff every vertex outside D
# has a neighbour in D.  No symmetry, no reduction.
import itertools, sys
import numpy as np
q = int(sys.argv[1])
mats = list(itertools.product(range(q), repeat=4))
N = len(mats)
adj = np.zeros((N, N), dtype=bool)
for i, a in enumerate(mats):
    for j, b in enumerate(mats):
        s = [(a[k] + b[k]) % q for k in range(4)]
        if i != j and (s[0] * s[3] - s[1] * s[2]) % q == 0:
            adj[i, j] = True
closed = adj | np.eye(N, dtype=bool)
bits = [int(''.join('1' if x else '0' for x in row[::-1]), 2) for row in closed]
full = (1 << N) - 1
for k in range(1, 7):
    cnt = 0
    for D in itertools.combinations(range(N), k):
        u = 0
        for d in D:
            u |= bits[d]
        if u == full:
            cnt += 1
    print(f"q={q} k={k}: dominating {k}-sets = {cnt}", flush=True)
    if cnt:
        print(f"gamma(tau(M_2(F_{q}))) = {k}")
        break
