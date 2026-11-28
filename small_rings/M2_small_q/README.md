# Domination parameters of tau(M_2(F_q)) for q = 2, 3, 4, 5

## Statement

For the total graph tau(M_2(F_q)) (distinct X, Y adjacent iff X + Y is singular):

| q | gamma | kappa | gamma_t |
|---|-------|-------|---------|
| 2 | 3 | 3 | 3 |
| 3 | 4 | 5 | 5 |
| 4 | 7 | 7 | 7 |
| 5 | 8 | 9 | 9 |

These values are proved by hand in the papers (paper I, Theorem 1.1(a),(c) and
Example 3.6; paper II, Corollary 4.3 and Theorem 1.2). The computations below
are independent checks. In addition, `small_commutative_rings.py` checks the
two commutative rings of order 9 used in paper I, Example 3.6:
Z/9Z (local): gamma = kappa = 3, gamma_t = 4; F_3 x F_3: gamma = 2, kappa = gamma_t = 3.

## Elementary relations used

* A covering D (every X has d in D with X + d singular) is a dominating set:
  X outside D is covered by some d != X. Hence gamma <= kappa.
* A total dominating set is a covering. Hence kappa <= gamma_t.
* In characteristic 2, X + X = 0 is singular, so for a dominating set D the
  set W(D) = {X : X + d invertible for all d in D} is disjoint from D, hence
  empty: D is a covering. Hence gamma = kappa.

## Programs

1. `m2_parameters.py` (SAT, PySAT with CaDiCaL 1.5.3). For each k it asks for a
   set of at most k matrices with the required property. Symmetry normalisation:
   * kappa: translate a member to 0; if two members have an invertible
     difference, map the other one to I by X -> PX, otherwise the second member
     is E11 and all differences are singular (two cases).
   * gamma, gamma_t: X -> PXQ (P, Q invertible) is an automorphism of the graph.
     A member d1 of least rank is taken in {0, E11, I}, and a member d2 of least
     rank among the rest is taken from an explicit list of orbit representatives
     of the stabiliser of d1 (orbits computed from all pairs (P, Q)).
   Every set returned is re-verified by a brute-force check. Values below the
   answer are certified by UNSAT answers.
2. `run_domsearch_n2.sh` compiles the exhaustive search program
   `../M3_F3/domination_check/domsearch.c` (an independent, non-SAT program, see
   the README there) and runs it with n = 2:
   Part B gives kappa, Part A gives the least size of a dominating set that is
   not a covering (odd q only), and gamma = min(Part A, kappa).
3. `small_commutative_rings.py`: brute force over all subsets for Z/9Z and F_3 x F_3.

## Reproduction

```
python3 m2_parameters.py            # q = 2, 3, 4   (about 2.5 minutes, dominated by kappa for q = 4)
sh run_domsearch_n2.sh [build_dir]  # q = 2, 3, 4, 5 (about 6 seconds)
python3 small_commutative_rings.py  # < 1 second
```

`python3 m2_parameters.py 5` also works but is slow with plain SAT (the UNSAT
instance kappa <= 8 was stopped unfinished after several minutes); for q = 5 use
`run_domsearch_n2.sh`. The value gamma_t(M_2(F_5)) = 9 follows from
kappa = 9 and the canonical total dominating set of size 2q - 1 (paper I,
Proposition 3.1(b)).

## Expected output

`logs/m2_parameters.log`, `logs/run_domsearch_n2.log`,
`logs/small_commutative_rings.log`. For example
```
q=4 part=B: least m with a solution = 7   (m=6: none)
q=5 part=B: least m with a solution = 9   (m=8: none)
q=5 part=A: least m with a solution = 8   (m=7: none)
```

Software: Python 3.14.2, python-sat 1.9.dev25 (CaDiCaL 1.5.3), Apple clang 12.
