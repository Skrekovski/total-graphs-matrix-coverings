"""Matrix-level test of the prime-field theorem (kappa(M_2(F_p)) = 2p-1) and of its proof mechanism.
For structured and random D in M_2(F_p), |D| = m <= 2p-2, we check
  (a) W(D) is non-empty (brute force)                      [the theorem]
  (b) mechanism: either some pair (v,a) "fires" (top form prod((dv-a) wedge u) not in (u1^p,u2^p)),
      or for every v the multiset Dv has a line with >= p points   [Theorem SC]
  (c) every firing pair (v,a) has an uncovered X with X v = -a      [Criterion A]"""
import sys, random, itertools, collections
import numpy as np
def run(p, trials, seed=7):
    random.seed(seed)
    xs = np.arange(p)
    X11, X12, X21, X22 = [g.ravel() for g in np.meshgrid(xs, xs, xs, xs, indexing='ij')]
    def W(D):
        ok = np.ones(p**4, dtype=bool)
        for d in D: ok &= (((X11+d[0])*(X22+d[3]) - (X12+d[1])*(X21+d[2])) % p != 0)
        return ok
    projv = [(1, t) for t in range(p)] + [(0, 1)]
    def fires(D, v):
        m = len(D); P = [((d[0]*v[0]+d[1]*v[1]) % p, (d[2]*v[0]+d[3]*v[1]) % p) for d in D]; out = []
        for a in itertools.product(range(p), repeat=2):
            f = [1]; ok = True
            for Q in P:
                w = ((Q[0]-a[0]) % p, (Q[1]-a[1]) % p)
                if w == (0, 0): ok = False; break
                g = [0]*(len(f)+1)
                for i, c in enumerate(f): g[i] = (g[i]+c*w[0]) % p; g[i+1] = (g[i+1]+c*w[1]) % p
                f = g
            if ok and any(f[j] for j in range(max(0, m-p+1), min(p-1, m)+1)): out.append(a)
        return P, out
    def maxline(P):
        best = 0
        for dx, dy in projv:
            c = collections.Counter((dx*Q[1]-dy*Q[0]) % p for Q in P); best = max(best, max(c.values()))
        return best
    mats = list(itertools.product(range(p), repeat=4))
    D0 = [(0, 0, 0, 0)] + [(x, 0, 0, 0) for x in range(1, p)] + [(0, x, 0, 0) for x in range(1, p)]
    Ddom = [(0, 0, 0, 0)] + [(1, t, 0, 1) for t in range(p)] + [(s, 0, 0, s) for s in range(2, p-1)]
    fam = []
    for i in range(len(D0)): fam.append(("D0 minus one", D0[:i]+D0[i+1:]))
    fam.append(("dominating set of [DS1, Prop. 2.1]", Ddom))
    for _ in range(trials):
        m = 2*p-2
        r = random.random()
        if r < 0.2: D = random.sample(mats, m); name = "random"
        elif r < 0.4:   # upper triangular with all values of d11
            D = [(x, random.randrange(p), 0, random.randrange(p)) for x in range(p)] + random.sample(mats, m-p); name = "p triangular + random"
        elif r < 0.6:   # p elements with the same first column
            c = (random.randrange(p), random.randrange(p))
            D = list({(c[0], random.randrange(p), c[1], random.randrange(p)) for _ in range(3*p)})[:p] + random.sample(mats, m-p); name = "p with common column + random"
        elif r < 0.8:   # perturbation of D0 / of the dominating set
            base = random.choice([D0, Ddom + [random.choice(mats)]]); D = random.sample(base, m-2) + random.sample(mats, 2); name = "perturbed D0 / dominating"
        else:           # all in a rank-one hyperplane x21 = 0
            D = random.sample([M for M in mats if M[2] == 0], m); name = "upper triangular"
        D = list(dict.fromkeys(D))
        fam.append((name, D))
    st = collections.Counter()
    for name, D in fam:
        w = W(D); nW = int(w.sum()); assert nW > 0, ("COVERING FOUND", name, D)
        allheavy = True; anyfire = False
        for v in projv:
            P, out = fires(D, v)
            if out:
                anyfire = True
                for a in out[:3]:
                    sel = w & ((X11*v[0]+X12*v[1]+a[0]) % p == 0) & ((X21*v[0]+X22*v[1]+a[1]) % p == 0)
                    assert sel.any(), "Criterion A violated"
                allheavy = False if maxline(P) < p else allheavy
            else:
                assert len(D) < p or maxline(P) >= p, "Theorem SC violated"
        st[name + (": fires" if anyfire else ": no pair fires, all projections heavy")] += 1
    print("p =", p, "sets tested", len(fam), "all uncovered sets nonempty; mechanism:")
    for k in sorted(st): print("    ", k, st[k])
for p, tr in ((3, 300), (5, 300), (7, 200), (11, 60), (13, 20)): run(p, tr)
