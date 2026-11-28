"""Checks of the lemmas behind Theorem SC (prime p), on explicit multisets P of AG(2,p).
 F_P = prod_{(a,b) in P}(x0 + a x1 + b x2),  J = (x0^p, x1^p, x2^p),  m = |P| <= 2p-2,  b = m-p.
 (1) [Lemma 'lines => J']  P is line-bad (for every a in F_p^2 the binary form prod((P-a) wedge u) lies in
     (u1^p,u2^p))  <=>  F_P in J.      (exhaustive p=3; random + structured p=5,7)
 (2) for F_P in J: unique A=(A0,A1,A2) of degree b with F = sum x_i^p A_i;
     E = sum x_i A_i equals F as a function on F_p^3; every distinct factor divides E; #distinct <= b+1;
     Jacobian det(dA_i/dx_j) == 0;  there is a point of P^2(F_p) on >= p factors (heavy point).
 Polynomials are dicts {(e0,e1,e2): coeff}."""
import sys, random, itertools, collections
def run(p, trials, seed=1):
    random.seed(seed)
    def padd(f, g, s=1):
        h = dict(f)
        for k, v in g.items():
            h[k] = (h.get(k, 0) + s*v) % p
            if h[k] == 0: del h[k]
        return h
    def pmul(f, g):
        h = {}
        for (a, b_, c), u in f.items():
            for (d, e, f_), v in g.items():
                k = (a+d, b_+e, c+f_); h[k] = (h.get(k, 0) + u*v) % p
        return {k: v for k, v in h.items() if v}
    def lin(P): return {(1, 0, 0): 1, **({(0, 1, 0): P[0] % p} if P[0] % p else {}), **({(0, 0, 1): P[1] % p} if P[1] % p else {})}
    def prod(Ps):
        f = {(0, 0, 0): 1}
        for P in Ps: f = pmul(f, lin(P))
        return f
    def diff(f, i):
        h = {}
        for k, v in f.items():
            if k[i] % p:
                kk = list(k); kk[i] -= 1; h[tuple(kk)] = (v*k[i]) % p
        return h
    def inJ(f): return all(max(k) >= p for k in f)
    def splitA(f):
        A = [{}, {}, {}]
        for k, v in f.items():
            i = [j for j in range(3) if k[j] >= p]; assert len(i) == 1
            kk = list(k); kk[i[0]] -= p; A[i[0]][tuple(kk)] = v
        return A
    def ev(f, u): return sum(v*pow(u[0], k[0], p)*pow(u[1], k[1], p)*pow(u[2], k[2], p) for k, v in f.items()) % p
    def linebad(Ps):
        m = len(Ps)
        for a in itertools.product(range(p), repeat=2):
            f = [1]; ok = True
            for P in Ps:
                w = ((P[0]-a[0]) % p, (P[1]-a[1]) % p)
                if w == (0, 0): ok = False; break
                g = [0]*(len(f)+1)
                for i, c in enumerate(f): g[i] = (g[i]+c*w[0]) % p; g[i+1] = (g[i+1]+c*w[1]) % p
                f = g
            if ok and any(f[j] for j in range(max(0, m-p+1), min(p-1, m)+1)): return False
        return True
    def divides_line(P, f):   # does x0 + a x1 + b x2 divide f ?  substitute x0 = -a x1 - b x2
        g = {}
        for k, v in f.items():
            t = {(0, k[1], k[2]): v}
            for _ in range(k[0]): t = pmul(t, {(0, 1, 0): (-P[0]) % p, (0, 0, 1): (-P[1]) % p})
            g = padd(g, t)
        return not g
    def heavy(Ps):   # max number of points of P (with multiplicity) on an affine line
        best = 0
        for dx, dy in [(1, t) for t in range(p)] + [(0, 1)]:
            c = collections.Counter((dx*P[1]-dy*P[0]) % p for P in Ps); best = max(best, max(c.values()))
        return best
    pts = list(itertools.product(range(p), repeat=2))
    def check_bad(Ps):
        m = len(Ps); b = m-p; F = prod(Ps); assert inJ(F)
        A = splitA(F)
        E = {}
        for i in range(3):
            e = [0, 0, 0]; e[i] = 1; E = padd(E, pmul(A[i], {tuple(e): 1}))
        for u in itertools.product(range(p), repeat=3): assert ev(E, u) == ev(F, u)
        distinct = set(Ps)
        assert all(divides_line(P, E) for P in distinct) and len(distinct) <= b+1
        J3 = [[diff(A[i], j) for j in range(3)] for i in range(3)]
        det = {}
        for perm, sg in [((0,1,2),1),((1,2,0),1),((2,0,1),1),((0,2,1),-1),((2,1,0),-1),((1,0,2),-1)]:
            det = padd(det, pmul(pmul(J3[0][perm[0]], J3[1][perm[1]]), J3[2][perm[2]]), sg)
        assert not det, "Jacobian nonzero!"
        assert heavy(Ps) >= p, "bad multiset without heavy line!"
    st = collections.Counter()
    # (1) equivalence line-bad <=> in J
    if p == 3:
        for m in (3, 4):
            for idx in itertools.combinations_with_replacement(range(9), m):
                Ps = [pts[i] for i in idx]; lb = linebad(Ps); j = inJ(prod(Ps)); assert lb == j; st['equiv'] += 1
                if j: check_bad(Ps); st['bad_checked'] += 1
    for _ in range(trials):
        m = random.randint(p, 2*p-2)
        mode = random.random()
        if mode < 0.3: Ps = [random.choice(pts) for _ in range(m)]
        elif mode < 0.6:  # few distinct points
            S = random.sample(pts, random.randint(1, 4)); Ps = [random.choice(S) for _ in range(m)]
        elif mode < 0.8:  # p-fold point + random
            Ps = [random.choice(pts)]*p + [random.choice(pts) for _ in range(m-p)]
        else:             # collinear multiset on a random line, few points
            P0 = random.choice(pts); d = random.choice([q_ for q_ in pts if q_ != (0, 0)])
            ts = random.sample(range(p), random.randint(1, min(4, p))); Ps = []
            for _ in range(m):
                t = random.choice(ts); Ps.append(((P0[0]+t*d[0]) % p, (P0[1]+t*d[1]) % p))
        j = inJ(prod(Ps))
        if p <= 7 or j:
            assert linebad(Ps) == j
            st['equiv'] += 1
        if j: check_bad(Ps); st['bad_checked'] += 1
    print("p =", p, dict(st), "all assertions passed")
for p, tr in ((3, 300), (5, 3000), (7, 1500), (11, 400), (13, 200)): run(p, tr)
