"""Criterion A for n = 3 over F_p (p = 2, 3).
D subset M_3(F_p), |D| = m <= 3(p-1).  For Q in GL_3 (only the plane spanned by the first two columns of Q
matters) and a in M_{3x2}: fibre  { X : (XQ)[:, :2] = -a },  free third column u.  Top form
   G(u) = prod_d ( c_d . u ),   c_d = cross product of the two columns of ((dQ)[:, :2] - a).
If G not in (u1^p,u2^p,u3^p) then the fibre contains an uncovered matrix.  We test
 (1) the implication (brute force), (2) how often the criterion fires (columns, and rows via transpose)."""
import sys, random, itertools, collections
import numpy as np
p = int(sys.argv[1]); trials = int(sys.argv[2]); m = int(sys.argv[3]) if len(sys.argv) > 3 else 3*(p-1)
random.seed(5)
def det3(M): 
    return (M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1]) - M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0]) + M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0])) % p
allX = np.array(list(itertools.product(range(p), repeat=9)), dtype=np.int64).reshape(-1, 3, 3)
def detv(A):
    return (A[:,0,0]*(A[:,1,1]*A[:,2,2]-A[:,1,2]*A[:,2,1]) - A[:,0,1]*(A[:,1,0]*A[:,2,2]-A[:,1,2]*A[:,2,0]) + A[:,0,2]*(A[:,1,0]*A[:,2,1]-A[:,1,1]*A[:,2,0])) % p
def W(D):
    ok = np.ones(len(allX), dtype=bool)
    for d in D: ok &= detv(allX + np.array(d)[None]) != 0
    return ok
# representatives Q for the 2-dim column subspaces: Q invertible with first two columns spanning the plane
planes = []
seen = set()
for cols in itertools.product(itertools.product(range(p), repeat=3), repeat=2):
    v1, v2 = np.array(cols[0]), np.array(cols[1])
    cr = tuple(np.cross(v1, v2) % p)
    if not any(cr): continue
    # normalise normal vector projectively
    lead = next(x for x in cr if x); inv = pow(int(lead), -1, p); key = tuple((x*inv) % p for x in cr)
    if key in seen: continue
    seen.add(key)
    for v3 in itertools.product(range(p), repeat=3):
        Q = np.array([v1, v2, np.array(v3)]).T
        if det3(Q.tolist()): planes.append(Q); break
def mulform(T, c):
    R = np.zeros_like(T)
    if c[0]: R[1:, :, :] += c[0]*T[:-1, :, :]
    if c[1]: R[:, 1:, :] += c[1]*T[:, :-1, :]
    if c[2]: R[:, :, 1:] += c[2]*T[:, :, :-1]
    return R % p
def fires(D, first_only=True):
    out = []
    for Q in planes:
        Pd = [((np.array(d) @ Q) % p)[:, :2] for d in D]
        for a in itertools.product(range(p), repeat=6):
            A = np.array(a).reshape(3, 2)
            T = np.zeros((p, p, p), dtype=np.int64); T[0, 0, 0] = 1
            for P in Pd:
                B = (P - A) % p; c = np.cross(B[:, 0], B[:, 1]) % p
                T = mulform(T, c)
                if not T.any(): break
            if T.any():
                out.append((Q, A))
                if first_only: return out
    return out
E = lambda i, j, x: tuple(tuple(x if (r, c) == (i, j) else 0 for c in range(3)) for r in range(3))
D0 = [E(0, 0, 0)] + [E(0, j, x) for j in range(3) for x in range(1, p)]
st = collections.Counter()
def test(D, name):
    w = W(D); nW = int(w.sum())
    fc = fires(D); fr = fires([tuple(zip(*d)) for d in D])
    for (Q, A) in fc:   # implication check: some X with (XQ)[:, :2] = -A uncovered
        XQ = (allX @ Q) % p
        sel = w & np.all((XQ[:, :, :2] + A[None]) % p == 0, axis=(1, 2))
        assert sel.any(), "Criterion A (n=3) violated"
    st[(name, "W empty" if nW == 0 else "W nonempty", "col fires" if fc else "col silent", "row fires" if fr else "row silent")] += 1
if trials == 0:   # exhaustive: all sets {0, A, B} (p = 2, m = 3); only the firing statistics (no W computation)
    allm = [tuple(map(tuple, x)) for x in allX.tolist()]
    cnt = collections.Counter()
    for A_, B_ in itertools.combinations(allm[1:], 2):
        D = [allm[0], A_, B_]
        fc = bool(fires(D)); fr = fc or bool(fires([tuple(zip(*d)) for d in D]))
        cnt[("col" if fc else ("row only" if fr else "SILENT"))] += 1
    print("exhaustive n=3 p=%d, D={0,A,B}:" % p, dict(cnt)); sys.exit()
for i in range(len(D0)): test(D0[:i]+D0[i+1:], "D0 minus one")
mats = [tuple(map(tuple, x)) for x in allX[np.random.RandomState(1).choice(len(allX), size=min(len(allX), 4000), replace=False)].tolist()]
for _ in range(trials):
    D = random.sample(mats, m); test(D, "random")
for _ in range(trials):
    D = random.sample(D0, m-1) + random.sample(mats, 1); test(D, "D0 perturbed")
for _ in range(trials):
    D = random.sample([M for M in mats if M[2][0] == 0 and M[2][1] == 0], min(m, 50)) ; test(D, "last row (0,0,*)")
print("n=3 p=%d m=%d" % (p, m))
for k in sorted(st): print("   ", k, st[k])
