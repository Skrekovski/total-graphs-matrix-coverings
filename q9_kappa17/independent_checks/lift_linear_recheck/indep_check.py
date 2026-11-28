"""Independent re-check of the linear lifting certificates. Shares no code with ../../lift_linear/.
Usage: python3 indep_check.py [REPO_DIR]   (REPO_DIR = the folder q9_kappa17; default: two levels up from this file)

F_9 = F_3[i], i^2 = -1, element a+bi coded a+3b (as in G2_q9_lift_sat.py / G2_q9_canon.py).
1. builds the next-to-leading equations by direct multiplication (no polynomial division),
2. kernel over F_9 WITHOUT any normalisation,
3. collision certificates on the unnormalised kernel (all x, all normals),
4. sanity: the lemma's equations hold on fibres that are actually covered, for 16-subsets of real 17-coverings.
"""
import ast, itertools, random, sys
from pathlib import Path

q = 9
def enc(a, b): return (a % 3) + 3 * (b % 3)
def dec(x): return x % 3, x // 3
ADD = [[enc(dec(x)[0] + dec(y)[0], dec(x)[1] + dec(y)[1]) for y in range(9)] for x in range(9)]
MUL = [[enc(dec(x)[0]*dec(y)[0] - dec(x)[1]*dec(y)[1], dec(x)[0]*dec(y)[1] + dec(x)[1]*dec(y)[0]) for y in range(9)] for x in range(9)]
NEG = [enc(-dec(x)[0], -dec(x)[1]) for x in range(9)]
INV = [None] + [next(y for y in range(9) if MUL[x][y] == 1) for x in range(1, 9)]
def sub(x, y): return ADD[x][NEG[y]]
# field sanity
for a, b, c in itertools.product(range(9), repeat=3):
    assert MUL[a][ADD[b][c]] == ADD[MUL[a][b]][MUL[a][c]]
assert MUL[3][3] == NEG[1]  # i^2 = -1

def polymul(f, g):  # univariate in t, lists of coefficients
    h = [0] * (len(f) + len(g) - 1)
    for i, a in enumerate(f):
        if a:
            for j, b in enumerate(g):
                h[i + j] = ADD[h[i + j]][MUL[a][b]]
    return h

def equations(P):
    """Rows over 2m unknowns (b_i0,b_i1). Homogeneous deg-(m-1) part H_x of
    f_x(u)=prod_i(det(a_i-x,u)+det(a_i-x,b_i)); coefficient of u0^k u1^(m-1-k), k exps < q.
    Encode bivariate homogeneous poly of degree d by coefficients indexed by power of u0."""
    m = len(P); rows = []
    for x in itertools.product(range(q), repeat=2):
        if x in P: continue  # f_x == 0 identically, no condition
        W = [(sub(a[0], x[0]), sub(a[1], x[1])) for a in P]
        # det(w,u) = w0*u1 - w1*u0 -> [coef u0^0 (i.e. u1), coef u0^1]
        Ls = [[w[0], NEG[w[1]]] for w in W]
        for k in range(m - q, q):
            row = []
            for i, w in enumerate(W):
                prod = [1]
                for j in range(m):
                    if j != i: prod = polymul(prod, Ls[j])
                c = prod[k]
                # c_i = det(w,b) = w0*b1 - w1*b0
                row += [MUL[NEG[w[1]]][c], MUL[w[0]][c]]
            rows.append(row)
    return rows

def kernel(rows, n):
    R = [r[:] for r in rows if any(r)]; piv = []; r0 = 0
    for c in range(n):
        p = next((k for k in range(r0, len(R)) if R[k][c]), None)
        if p is None: continue
        R[r0], R[p] = R[p], R[r0]
        iv = INV[R[r0][c]]; R[r0] = [MUL[iv][v] for v in R[r0]]
        for k in range(len(R)):
            if k != r0 and R[k][c]:
                t = R[k][c]; R[k] = [sub(a, MUL[t][b]) for a, b in zip(R[k], R[r0])]
        piv.append(c); r0 += 1
    free = [c for c in range(n) if c not in piv]
    basis = []
    for f in free:
        v = [0] * n; v[f] = 1
        for k, p in enumerate(piv): v[p] = NEG[R[k][f]]
        basis.append(v)
    return basis

def dot(r, v):
    s = 0
    for a, b in zip(r, v): s = ADD[s][MUL[a][b]]
    return s

def normal(w):  # canonical normal phi with phi.w = 0, w != 0
    if w[0] == 0: return (1, 0)
    return (NEG[MUL[w[1]][INV[w[0]]]], 1)

def certificates(P, basis):
    m = len(P); out = []
    for x in itertools.product(range(q), repeat=2):
        if x in P: continue
        groups = {}
        for i, a in enumerate(P):
            phi = normal((sub(a[0], x[0]), sub(a[1], x[1])))
            # intercept functional phi.b_i evaluated on every basis vector
            f = tuple(ADD[MUL[phi[0]][B[2*i]]][MUL[phi[1]][B[2*i+1]]] for B in basis)
            groups.setdefault(phi, set()).add(f)
        t = {phi: len(s) for phi, s in groups.items()}; T = sum(t.values())
        for phi, c in t.items():
            if c < q and T - c < q: out.append((x, phi, c, T - c))
    return out

def is_cover(D):  # D list of (a0,b0,a1,b1) = matrix [[a0,b0],[a1,b1]]; X-d convention, direct dets
    for X in itertools.product(range(q), repeat=4):
        ok = False
        for d in D:
            e = [sub(X[k], d[k]) for k in range(4)]
            if sub(MUL[e[0]][e[3]], MUL[e[1]][e[2]]) == 0: ok = True; break
        if not ok: return False
    return True

def fibre_covered(D, x):
    for u in itertools.product(range(q), repeat=2):
        if not any(sub(MUL[sub(x[0], d[0])][sub(u[1], d[3])], MUL[sub(u[0], d[1])][sub(x[1], d[2])]) == 0 for d in D):
            return False
    return True

def main():
    root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[2]
    files = sorted((root / 'classes').glob('case*_class?.txt'))
    assert len(files) == 9
    for fp in files:
        data = ast.literal_eval(fp.read_text().strip())
        P = [tuple(p) for p, mu in data for _ in range(mu)]
        m = len(P); assert m == 16
        rows = equations(P); B = kernel(rows, 2 * m)
        for v in B: assert all(dot(r, v) == 0 for r in rows)
        # trivial symmetries must be in the kernel
        for v in ([1, 0] * m, [0, 1] * m, [c for a in P for c in a]): assert all(dot(r, v) == 0 for r in rows)
        cs = certificates(P, B)
        best = min(cs, key=lambda c: c[2] + c[3]) if cs else None
        print(f'{fp.name}: m={m} rank={2*m-len(B)} unnormalised_kernel_dim={len(B)} '
              f'fibres_with_certificate={len(set(c[0] for c in cs))} best={best}', flush=True)
        assert cs, 'NO CERTIFICATE'
    # sanity: 16-subsets of genuine 17-coverings (D0 = {[[t,0],[0,0]]} u {[[0,0],[t,0]]}? use cone covering below)
    rng = random.Random(1)
    # covering of size 17: d = [[t,0],[0,0]] (t in F9) and [[0,0],[0,s]]... verify directly instead of trusting
    D0 = [(t, 0, 0, 0) for t in range(9)] + [(0, 0, 0, s) for s in range(1, 9)]
    if not is_cover(D0):
        D0 = [(t, 0, 0, 0) for t in range(9)] + [(0, s, 0, 0) for s in range(1, 9)]
    assert is_cover(D0), 'no control covering'
    def mm(A, Bm):  # 2x2 products, tuple (a00,a01,a10,a11)
        return (ADD[MUL[A[0]][Bm[0]]][MUL[A[1]][Bm[2]]], ADD[MUL[A[0]][Bm[1]]][MUL[A[1]][Bm[3]]],
                ADD[MUL[A[2]][Bm[0]]][MUL[A[3]][Bm[2]]], ADD[MUL[A[2]][Bm[1]]][MUL[A[3]][Bm[3]]])
    def gl():
        while True:
            g = tuple(rng.randrange(9) for _ in range(4))
            if sub(MUL[g[0]][g[3]], MUL[g[1]][g[2]]): return g
    tested = 0
    for trial in range(6):
        L, R, T = gl(), gl(), tuple(rng.randrange(9) for _ in range(4))
        D = [tuple(ADD[a][b] for a, b in zip(mm(mm(L, (d[0], d[1], d[2], d[3])), R), T)) for d in D0]
        D16 = D[:]; del D16[rng.randrange(17)]
        P = [(d[0], d[2]) for d in D16]; bvec = [c for d in D16 for c in (d[1], d[3])]
        rows_by_x = {}
        idx = 0
        for x in itertools.product(range(q), repeat=2):
            if x in P: continue
            rows_by_x[x] = equations_x = None
        rows = equations(P)
        xs = [x for x in itertools.product(range(q), repeat=2) if x not in P]
        assert len(rows) == 2 * len(xs)
        for n, x in enumerate(xs):
            # matrix with first column x: X=[[x0,u0],[x1,u1]]; tuple order (a00,a01,a10,a11): a=(d[0],d[2]), b=(d[1],d[3])
            if fibre_covered(D16, x):
                tested += 1
                assert dot(rows[2*n], bvec) == 0 and dot(rows[2*n+1], bvec) == 0, ('LEMMA FAILS', x)
    print(f'sanity: lemma equations hold on {tested} covered fibres of 16-subsets of real 17-coverings', flush=True)
    print('INDEPENDENT CHECK PASSED')

if __name__ == '__main__': main()
