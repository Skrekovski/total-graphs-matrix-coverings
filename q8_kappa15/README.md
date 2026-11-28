# κ(M₂(F₈)) = 15

## Statement

**Theorem.** κ(M₂(F₈)) = γ(τ(M₂(F₈))) = γ_t(τ(M₂(F₈))) = 15.

Here κ(M₂(F_q)) is the least number of additive translates of the set of singular matrices
that cover M₂(F_q), and τ(R) is the total graph of the ring R. This confirms the conjecture
κ(M₂(F_q)) = 2q − 1 for q = 8, the smallest prime power not covered by the bound
κ(M₂(F_q)) ≥ 2q − q/p of the companion paper [DS2] (which gives only 12 for q = 8) and not
covered by its treatment of q ≤ 5.

**Which paper statement it supports.** It complements [DS2] (Covering 2×2 matrices over finite
fields by translates of the singular matrices) and [DS1, Theorem 1.1, Proposition 3.1]
(Domination versus covering in total graphs of finite rings): in characteristic two γ = κ, and the
canonical set D₀ gives γ_t ≤ 15. It is not used in the proofs of either paper.

## Contents

| Path | Content |
|---|---|
| `note/kappa_M2_F8.tex`, `note/kappa_M2_F8.pdf` | Standalone note (9 pages) with the complete proof. |
| `scripts/q8_constants.py` | Exact re-verification of all finite arithmetic in the proof (pure Python 3). |
| `scripts/pg28_blocking_bound.py` | SAT confirmation of b(8) ≥ 13 (PySAT, CaDiCaL 1.5.3). |
| `logs/` | Outputs of the scripts. |

## Structure of the proof

The proof is a counting argument in PG(3,8) and uses no computer.

1. **Line model** (Section 2). Matrices X ↔ lines L_X of PG(3,q) skew to a fixed line L; a
   covering is a set of m lines such that every line skew to L meets one of them.
2. **General tools** (Section 3, every q, q ≤ m ≤ 2q−2): missing-point lemma; lacunary-polynomial
   theorem giving a free line through every point of L in every plane through L; excess lemma
   (good planes carry nontrivial blocking sets, so μ, k ≤ m − q − r(q) + 1).
3. **Blocking sets of PG(2,8)** (B8): b(8) = 13; via Szőnyi's theorem every 13-point nontrivial
   blocking set has intersection numbers 1, 3, 5 and at least four tangents per point.
4. **Structure lemma for m = 14** (Lemma 4.2): μ, k ≤ 3; each triple point determines a unique
   triple plane (K_Y = 6, neighbour counts N ∈ {2,4}); triple points and triple planes are in
   bijection.
5. **Weighted cubic count** (Steps 1–4): the identity
   Σ_u f(i(u)) = −600 + Σ_v b(N(v)) + 384 (T_pt + T_pl) with f(i) = (i−1)(i−3)(i−4) ≥ 0,
   redistributed by claims and refunds to members; every member cost is ≤ 104/3, so
   0 ≤ −600 + 14·104/3 = −344/3, a contradiction. Coverings with fewer than 14 members are
   excluded by enlarging them to 14 members.

Literature used: Jamison / Brouwer–Schrijver (affine blocking sets), Bruen, Szőnyi,
Blokhuis–Brouwer (only for the optional SAT check), and b(8) = 13 (Innamorati–Zuanni;
Pambianco–Storme), which is also confirmed by `pg28_blocking_bound.py`.

## Reproduction

From this folder:

```
python3 scripts/q8_constants.py            # expected last line: ALL CHECKS PASSED   (~4 s)
python3 scripts/pg28_blocking_bound.py 12  # expected: ... at most 12 points (normalised): UNSAT   (<1 s)
python3 scripts/pg28_blocking_bound.py 13  # positive control: SAT, prints a 13-point blocking set
```

`q8_constants.py` checks:
1. the blocking set B₀ of PG(2,8) (13 points, blocking, line-free, minimal, intersection numbers
   {1,3,5}, ≥ 4 tangents per point);
2. all transversal numbers of Step 1 (4745 lines, 648, 81, 135, 9, 17, 16, 70, 70, 134), by brute
   force in PG(3,8);
3. the identity with constant −600 as an algebraic identity (2000 random exact parameter sets);
4. the refund identities 2Λ₁ − Λ₂ = (29i−136)/6 and Λ₁ + Λ₂ − Λ₃ = (i+22)/6;
5. Step 2: claims ≤ f(i) for 1 ≤ i ≤ 15, ε ∈ {0,1}; equality (with positive claim) exactly at
   (5,0), (6,0), (7,1) with values 8, 30, 72;
6. Step 3: the constants 472, 44, −88/3, 18 + 15N/2 and the closed forms of Z₁, Z₂, Z₃;
7. Step 4: both tables of maximal corrected member costs (all 13 entries reproduce) and
   −600 + 14·104/3 = −344/3.

All checks pass (`logs/q8_constants.log`). `pg28_blocking_bound.py` needs `python-sat`;
`q8_constants.py` needs only the standard library.

Software used for the logs: Python 3.14.2, python-sat 1.9.dev25 (CaDiCaL 1.5.3).

## References

- [DS1] D. Dolžan, R. Škrekovski, Domination versus covering in total graphs of finite rings,
  manuscript (2026).
- [DS2] D. Dolžan, R. Škrekovski, Covering 2×2 matrices over finite fields by translates of the
  singular matrices, manuscript (2026).
