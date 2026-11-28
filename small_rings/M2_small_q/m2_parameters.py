#!/usr/bin/env python3
"""Exact domination parameters of the total graph tau(M_2(F_q)) for small q.

For R = M_2(F_q) the total graph tau(R) has vertex set R, and distinct X, Y are
adjacent when X + Y is singular.  The script computes

  gamma(q)   = domination number of tau(R)
               (every X outside D has a neighbour d in D, d != X),
  kappa(q)   = covering number: least |D| such that every X has some d in D
               with X + d singular (d = X allowed),
  gamma_t(q) = total domination number
               (every X has a neighbour d in D with d != X),

by SAT (PySAT, CaDiCaL 1.5.3) with a cardinality constraint |D| <= k, for
k = 1, 2, ... until the first satisfiable instance.

Symmetry normalisation (sound):
  * kappa: if D covers, so does D + c for every c (X -> X + c is a bijection
    and (X + c) + d = X + (d + c)); hence we may assume 0 in D.
    If two members have an invertible difference, translate one of them to 0
    and map the other to I by X -> P X (which fixes 0); otherwise all
    differences are singular and the second member can be taken to be E11.
  * gamma, gamma_t: X -> P X Q with P, Q invertible is a graph automorphism of
    tau(R) (P(X+Y)Q is singular iff X+Y is).  Let d1 be a member of least rank
    and d2 a member of least rank among the others.  We may take d1 in
    {0, E11, I}; all members then have rank >= rank(d1), and d2 may be taken
    to be a representative of an orbit of the stabiliser of d1 (the orbits are
    computed explicitly from all pairs (P,Q)); members other than d1 have
    rank >= rank(d2).  Each case is one SAT call with assumptions.

Each optimal set returned by the solver is re-verified by a direct brute-force
check that shares no code with the SAT encoding (determinants recomputed from
the field tables), and the value k-1 is certified by UNSAT answers.

Elementary inequalities used to avoid redundant SAT calls: a covering is a
dominating set (X outside D is covered by some d != X), so gamma <= kappa; a
total dominating set is a covering, so kappa <= gamma_t; in characteristic 2,
X + X = 0 is singular, so a dominating set D satisfies W(D) = {X : X + d
invertible for all d in D} = empty, i.e. D is a covering, and gamma = kappa.

usage: python3 m2_parameters.py [q ...]   (default: 2 3 4; q in {2,3,4,5,7};
       q = 5 by plain SAT is slow, see README for the fast exact check)
"""
import itertools
import sys
import time

from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
from pysat.solvers import Solver


def field(q):
    """Return (add, mul) tables of F_q for q prime or q = 4."""
    if q == 4:  # F_4 = {0,1,w,w^2} coded 0,1,2,3; addition is XOR
        mt = [[0, 0, 0, 0], [0, 1, 2, 3], [0, 2, 3, 1], [0, 3, 1, 2]]
        return [[a ^ b for b in range(4)] for a in range(4)], mt
    assert all(q % p for p in range(2, q)), "q must be prime or 4"
    return ([[(a + b) % q for b in range(q)] for a in range(q)],
            [[(a * b) % q for b in range(q)] for a in range(q)])


def setup(q):
    add, mul = field(q)
    mats = list(itertools.product(range(q), repeat=4))  # (a,b,c,d) = [[a,b],[c,d]]
    idx = {x: i for i, x in enumerate(mats)}
    # in every characteristic: det = ad - bc;  -bc is the additive inverse of bc
    neg = [next(y for y in range(q) if add[x][y] == 0) for x in range(q)]

    def det(x):
        a, b, c, d = x
        return add[mul[a][d]][neg[mul[b][c]]]

    def plus(x, y):
        return tuple(add[s][t] for s, t in zip(x, y))

    sing = [[j for j, y in enumerate(mats) if det(plus(x, y)) == 0] for x in mats]
    def rank(x):
        return 0 if x == (0, 0, 0, 0) else (2 if det(x) != 0 else 1)

    return mats, idx, sing, det, plus, rank


def matmul(x, y, add, mul):
    a, b, c, d = x
    e, f, g, h = y
    return (add[mul[a][e]][mul[b][g]], add[mul[a][f]][mul[b][h]],
            add[mul[c][e]][mul[d][g]], add[mul[c][f]][mul[d][h]])


def orbit_reps(group, cands, add, mul):
    """Representatives of the orbits of {X -> P X Q : (P,Q) in group} on cands."""
    parent = {x: x for x in cands}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for P, Q in group:
        for x in cands:
            y = matmul(matmul(P, x, add, mul), Q, add, mul)
            assert y in parent, "candidate set not invariant"
            a, b = find(x), find(y)
            if a != b:
                parent[a] = b
    return sorted({find(x) for x in cands})


def cases(q, param, mats, det, rank):
    """Normalised cases: lists of (literals forced true, matrices forbidden, extra clause tag).

    gamma, gamma_t: let d1 be a member of least rank and d2 a member of least
    rank in D minus d1.  Applying X -> P X Q we may take d1 in {0, E11, I}, and
    then d2 a representative of an orbit of Stab(d1) = {(P,Q): P d1 Q = d1}.
    kappa: translate a member to 0; if some difference is invertible take
    d2 = I, otherwise d2 = E11 and all differences of members are singular.
    """
    add, mul = field(q)
    Z, E, I = (0, 0, 0, 0), (1, 0, 0, 0), (1, 0, 0, 1)
    if param == 'kappa':
        return [([Z, I], [], False), ([Z, E], [], True)]
    GL = [x for x in mats if det(x) != 0]
    pairs = [(P, Q) for P in GL for Q in GL]
    rank1 = [x for x in mats if rank(x) == 1]
    out = [([Z, E], [], False), ([Z, I], rank1, False)]
    stabE = [(P, Q) for P, Q in pairs if matmul(matmul(P, E, add, mul), Q, add, mul) == E]
    for r in orbit_reps(stabE, rank1, add, mul):
        if r != E:
            out.append(([E, r], [Z], False))
    for r in orbit_reps(stabE, GL, add, mul):
        out.append(([E, r], [Z] + [x for x in rank1 if x != E], False))
    stabI = [(P, Q) for P, Q in pairs if matmul(P, Q, add, mul) == I]
    for r in orbit_reps(stabI, GL, add, mul):
        if r != I:
            out.append(([I, r], [Z] + rank1, False))
    return out


def solve(q, param, mats, idx, sing, det, rank, kmax, kmin=1):
    n = len(mats)
    clauses = []
    for i in range(n):
        if param == 'kappa':
            clauses.append([j + 1 for j in sing[i]])
        elif param == 'gamma':
            clauses.append([i + 1] + [j + 1 for j in sing[i] if j != i])
        else:  # gamma_t
            clauses.append([j + 1 for j in sing[i] if j != i])
    # kappa, case d2 = E11: all pairwise differences singular
    diffcl = []
    if param == 'kappa':
        add, mul = field(q)
        neg = [next(y for y in range(q) if add[x][y] == 0) for x in range(q)]
        for i, x in enumerate(mats):
            for j in range(i + 1, n):
                y = mats[j]
                if det(tuple(add[s][neg[t]] for s, t in zip(x, y))) != 0:
                    diffcl.append([-(i + 1), -(j + 1)])
    cs = cases(q, param, mats, det, rank)
    ncalls = 0
    for k in range(kmin, kmax + 1):
        pool = IDPool(start_from=n + 1)
        card = CardEnc.atmost(lits=list(range(1, n + 1)), bound=k, vpool=pool,
                              encoding=EncType.seqcounter).clauses
        if k == 1:  # a single member: it is equivalent to 0, E11 or I (or 0 for kappa)
            todo = [([st], [], False) for st in
                    ([(0, 0, 0, 0)] if param == 'kappa' else [(0, 0, 0, 0), (1, 0, 0, 0), (1, 0, 0, 1)])]
        else:       # at least two members may be assumed (supersets of size <= k)
            todo = cs
        for extra in (False, True):
            sub = [c for c in todo if c[2] == extra]
            if not sub:
                continue
            with Solver(name='cadical153', bootstrap_with=clauses + card + (diffcl if extra else [])) as s:
                for pos, forb, _ in sub:
                    ncalls += 1
                    if s.solve(assumptions=[idx[x] + 1 for x in pos] + [-(idx[x] + 1) for x in forb]):
                        model = s.get_model()
                        D = [mats[i] for i in range(n) if model[i] > 0]
                        return k, D, ncalls, len(cs)
    return None, None, ncalls, len(cs)


def verify(param, D, mats, det, plus):
    """Brute-force check of the defining property, independent of the encoding."""
    Dset = set(D)
    for x in mats:
        if param == 'kappa':
            ok = any(det(plus(x, d)) == 0 for d in D)
        elif param == 'gamma':
            ok = x in Dset or any(d != x and det(plus(x, d)) == 0 for d in D)
        else:
            ok = any(d != x and det(plus(x, d)) == 0 for d in D)
        if not ok:
            return False
    return True


def main():
    qs = [int(a) for a in sys.argv[1:]] or [2, 3, 4]
    t_all = time.time()
    print("q  parameter  value  witness (matrices [[a,b],[c,d]] as a,b,c,d)   time", flush=True)
    for q in qs:
        mats, idx, sing, det, plus, rank = setup(q)
        res = {}
        for param in ('kappa', 'gamma', 'gamma_t'):
            t0 = time.time()
            # elementary inequalities (see README): gamma <= kappa <= gamma_t,
            # and gamma = kappa in characteristic 2
            if param == 'gamma' and q % 2 == 0:
                k, D, note = res['kappa'], res['kappa_D'], 'gamma = kappa (characteristic 2)'
            else:
                kmin = res['kappa'] if param == 'gamma_t' else 1
                kmax = res['kappa'] if param == 'gamma' else 2 * q + 1
                k, D, ncalls, ncases = solve(q, param, mats, idx, sing, det, rank, kmax, kmin)
                note = f"{ncases} cases, {ncalls} SAT calls" + (", search started at kappa" if param == 'gamma_t' else '')
            assert D is not None and len(D) <= k
            assert verify(param, D, mats, det, plus), "witness failed verification"
            res[param], res[param + '_D'] = k, D
            w = ' '.join(''.join(map(str, x)) for x in sorted(D))
            print(f"{q}  {param:8s}  {k:3d}    {w}   {time.time() - t0:.1f}s ({note})", flush=True)
    print(f"total time {time.time() - t_all:.1f}s")


if __name__ == '__main__':
    main()
