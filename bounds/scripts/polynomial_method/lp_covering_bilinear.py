"""Delsarte-type LP lower bound for K_R(q^n, n, n-1) = kappa(M_n(F_q)) in the bilinear forms scheme H_q(n,n).
For a code C (|C| = M) with rank covering radius <= n-1:
  inner distribution a_0=1, a_k >= 0, sum a_k = M, Delsarte inequalities sum_k a_k Q_j(k) >= 0;
  for x in M_n(F_q) let beta(x) = (B_0..B_n), B_i = #{c : rank(x-c) = i}; covering: B_0+..+B_{n-1} >= 1, B_0 <= 1.
  Let h(beta) be the fraction of x with profile beta.  Then
     sum h = 1,  sum h*beta_i = M v_i/|X|,  sum h*beta_i*beta_j = (M/|X|) sum_k a_k p^k_{ij}.
The LP (variables a_k, h(beta)) is a relaxation; the least M for which it is feasible is a lower bound.
This uses exactly the 2-point information (inner distribution) + integrality of the local profiles."""
import sys, itertools
from fractions import Fraction as Fr
import numpy as np
from scipy.optimize import linprog
def gauss(n, k, q):
    if k < 0 or k > n: return 0
    num = den = 1
    for i in range(k): num *= q**(n-i) - 1; den *= q**(i+1) - 1
    return num // den
def scheme(n, q):
    N = q**(n*n)
    v = [gauss(n, i, q) * int(np.prod([q**n - q**j for j in range(i)], dtype=object)) if i else 1 for i in range(n+1)]
    assert sum(v) == N
    P = [[sum((-1)**(k-j) * q**(j*n + (k-j)*(k-j-1)//2) * gauss(n-j, n-k, q) * gauss(n-i, j, q) for j in range(k+1)) for i in range(n+1)] for k in range(n+1)]
    # P[k][i] = P_k(i); checks
    assert all(P[k][0] == v[k] for k in range(n+1))
    for k in range(n+1):
        for l in range(n+1):
            s = sum(v[i]*P[k][i]*P[l][i] for i in range(n+1)); assert s == (N*v[k] if k == l else 0)
    pk = [[[Fr(sum(v[l]*P[i][l]*P[j][l]*P[k][l] for l in range(n+1)), N*v[k]) for j in range(n+1)] for i in range(n+1)] for k in range(n+1)]
    assert all(x.denominator == 1 and x >= 0 for a in pk for b in a for x in b)
    return N, v, P, pk
def feasible(n, q, M, sch):
    N, v, P, pk = sch
    profs = [b for b in itertools.product(range(M+1), repeat=n+1) if sum(b) == M and b[0] <= 1 and b[n] <= M-1]
    nv = n + len(profs)                      # a_1..a_n, h(...)
    Aeq = []; beq = []; Aub = []; bub = []
    Aeq.append([1.0]*n + [0.0]*len(profs)); beq.append(M-1.0)
    for j in range(1, n+1):                  # Delsarte: sum_k a_k Q_j(k) >= 0, Q = P (self-dual)
        Aub.append([-float(P[j][k]) for k in range(1, n+1)] + [0.0]*len(profs)); bub.append(float(P[j][0]))
    Aeq.append([0.0]*n + [1.0]*len(profs)); beq.append(1.0)
    sc = float(N)
    for i in range(n+1):
        Aeq.append([0.0]*n + [float(b[i]) for b in profs]); beq.append(M*v[i]/sc)
    for i in range(n+1):
        for j in range(i, n+1):
            # sum h b_i b_j - (M/N) sum_{k>=1} a_k p^k_ij = (M/N) p^0_ij
            Aeq.append([-M*float(pk[k][i][j])/sc for k in range(1, n+1)] + [float(b[i]*b[j]) for b in profs])
            beq.append(M*float(pk[0][i][j])/sc)
    Aeq = np.array(Aeq); beq = np.array(beq)
    # scale rows
    s = np.maximum(np.abs(Aeq).max(axis=1), 1e-300); Aeq = Aeq/s[:, None]; beq = beq/s
    Aub = np.array(Aub); bub = np.array(bub); s = np.abs(Aub).max(axis=1); Aub = Aub/s[:, None]; bub = bub/s
    res = linprog(np.zeros(nv), A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq, bounds=[(0, None)]*nv, method="highs")
    return res.status == 0
if __name__ == "__main__":
    cases = [(2, q) for q in (2, 3, 4, 5, 7, 8, 9, 11, 13)] + [(3, 2), (3, 3), (3, 4), (4, 2), (4, 3), (5, 2)]
    print("%3s %3s %14s %10s %10s %12s" % ("n", "q", "sphere bound", "LP bound", "n(q-1)+1", "known kappa"))
    known = {(2,2):3,(2,3):5,(2,4):7,(2,5):9,(2,7):13,(2,8):15,(3,2):4,(3,3):7,(4,2):5}
    for n, q in cases:
        sch = scheme(n, q); N, v = sch[0], sch[1]
        sphere = -(-N // (N - v[n]))
        M = sphere
        while M <= n*(q-1)+1 and not feasible(n, q, M, sch): M += 1
        print("%3d %3d %14d %10d %10d %12s" % (n, q, sphere, M, n*(q-1)+1, known.get((n, q), "?")), flush=True)
