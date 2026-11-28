# Further bounds and generalisations (not in the papers)

Supplementary notes to [DS1] (Domination versus covering in total graphs of finite rings) and
[DS2] (Covering 2×2 matrices over finite fields by translates of the singular matrices).
κ(M_n(F_q)) denotes the least number of translates of the singular matrices covering M_n(F_q);
the conjecture is κ(M_n(F_q)) = n(q−1)+1. None of the results here is used in the papers.

## Notes

| Note | Pages | Main statements |
|---|---|---|
| `notes/lower_bounds_M2.tex/.pdf` | 9 | Theorem 1.1: κ(M₂(F_q)) ≥ min{2q−1, b(q)} for q ≥ 3 and κ(M₂(F_q)) ≥ b(q)+1 for q ≥ 7 (b(q) = least size of a nontrivial blocking set of PG(2,q)); hence ≥ q+⌈√q⌉+2, and ≥ (3p+5)/2 for primes p ≥ 7. Theorem 1.2 (5.1): three-dimensional pair count m(m−1) ≥ 2q(3q−3−m), so κ ≥ (√7−1)q − O(1) ≈ 1.6458q. Theorem 1.3 (6.4): cubic count, κ ≥ m₀(q) ≥ c₀q − O(1), c₀ = 1.66731… (root of 8x³+29x²−49x−36). |
| `notes/t_fold_coverings.tex/.pdf` | 7 | t-fold coverings (every matrix covered ≥ t times). Row-supported t-fold coverings ↔ t-fold affine blocking sets, κ_t ≤ τ_t(n,q) ≤ t(2q−t)+(n−2)t(q−1); κ_q(M₂(F_q)) = q² for every q; |D| ≥ tq for t-fold coverings of M₂(F_q) with |D| < q²; κ_t(M₃(F₂)) = 4,6,7,8 for t = 1..4 (computer); tables of τ_t and κ_t for small (n,q). Conjecture κ_t = τ_t for t ≤ q. |
| `notes/polynomial_method.tex/.pdf` | 9 | Fibre Nullstellensatz criterion (threshold exactly n(q−1)); products of ≤ 2p−2 linear forms in (x₀^p,x₁^p,x₂^p) with a nonvanishing point have p concurrent factors (Jacobian argument); **second, independent proof of κ(M₂(F_p)) = 2p−1 for every prime p** (the proof in [DS2] uses Rédei polynomials and Lucas' theorem instead); q = 4 exceptions (hyperovals); Delsarte LP bound only q+1; recorded dead ends. |

Dependencies on the literature: Jamison / Brouwer–Schrijver (affine blocking sets), Bruen
(b(q) ≥ q+√q+1), Blokhuis (b(p) ≥ 3(p+1)/2), Glynn / De Boeck (maximal partial spreads), Alon
(Combinatorial Nullstellensatz), Ball, Blokhuis, Bruen, Landjev–Rousseva, Zanella (multiple
blocking sets, t-fold note). Statements quoted from [DS1, DS2]: monotonicity κ(M_n) ≥ κ(M_{n−1})
[DS2, Thm 5.1] (so all bounds hold for every n ≥ 2) and γ(τ(M₂(F_q))) = min{κ, 2q−2} for odd q
[DS1, Thm 1.1(b)] (so for odd q the bounds also hold for the domination number).

### Which bound is best

`scripts/bounds_table/bounds_table.py` compares, for every prime power q ≤ 1024, the bounds
b(q)+1 (with Bruen/Blokhuis lower bounds for b(q)), the pair count, the cubic bound m₀(q), and
2q − q/p of [DS2]:

- q prime: 2q − q/p = 2q − 1 is exact.
- q = p^h, p ≥ 5, h ≥ 2: 2q − q/p is the best (e.g. κ(M₂(F₂₅)) ≥ 45).
- q = 2^h ≥ 16: the cubic bound is the best known (q = 16, 32, 64, 128, 256, 512, 1024:
  27, 53, 107, 213, 427, 854, 1707), since c₀ > 3/2.
- q = 3^h: the cubic bound and 2q − q/p coincide for q = 9, 27, 81, 243, 729 (15, 45, 135, 405,
  1215), although c₀ > 5/3 (m₀(q) − c₀q ≈ −0.5).
- q = 4, 8: the exact values κ = 7 [DS2] and κ = 15 (`../q8_kappa15`) are known.

## Scripts and logs

All Python scripts were run with Python 3.14.2, python-sat 1.9.dev25 (CaDiCaL 1.5.3), numpy;
`lp_covering_bilinear.py` additionally needs scipy (run with SageMath 10.5's Python, scipy 1.12).
C programs: `cc -O2 -o <name> <name>.c` (on macOS a freshly built binary may need
`codesign -f -s - <name>`).

### `scripts/bounds_table/` (lower_bounds_M2)

| Command | Expected output | Time |
|---|---|---|
| `python3 bounds_table.py` | checks of every numerical claim of `lower_bounds_M2` (final polynomial identity in the b(q)+1 proof; table values 26,41,44,…; 27,42,45,…; equality of pair count and b(q)+1 bound only at q = 17,19; min_{25≤q<3000} (m₀(q) − c₀q) = −0.523 ≥ −0.53; leading term of Ψ), comparison table, last line `ALL CHECKS PASSED` | 1 s |

Log: `logs/bounds_table/bounds_table.log`.

### `scripts/tfold/` (t_fold_coverings)

| Command (run inside `scripts/tfold`) | Purpose / expected output | Time |
|---|---|---|
| `python3 tf.py row n q t` | τ_t(n,q) by SAT, e.g. `tf.py row 2 3 2` → `TAU n=2 q=3 t=2: 8` | < 1 s for small cases |
| `python3 tf.py check n q t k r [secs]` | is there a t-fold covering of M_n(F_q) of size k containing 0 and J_r with all differences of rank ≥ r? e.g. `tf.py check 3 2 1 3 1` → UNSAT | seconds to the time limit |
| `python3 tfold2.py min n q t` | exact κ_t by increasing k, e.g. `tfold2.py min 2 2 1` → `KAPPA n=2 q=2 t=1: 3` | < 1 s |
| `python3 orbsplit2.py q t k secs -1` | orbit split + fibre constraints, e.g. `orbsplit2.py 4 2 9 120 -1` → `RESULT ALL UNSAT` (κ₂(M₂(F₄)) ≥ 10) | 5 s |
| `python3 orbsplit.py q t k [secs] [first] [only]` | orbit split without fibre constraints | |
| `bf32 t k` (C) | exhaustive check for M₃(F₂); `bf32 1 3` → 0 coverings; `bf32 2 5` → 0 coverings (κ₂(M₃(F₂)) = 6); `bf32 1 4` finds coverings (control) | 0.2 s / 2 s |

Logs in `logs/tfold/` are the runs quoted in the note (lines "(run stopped by the wall-clock
limit)" mark runs that hit the 15-minute limit).

### `scripts/polynomial_method/` (polynomial_method)

| Command (run inside the folder) | Purpose / expected output | Time |
|---|---|---|
| `python3 gf.py` | field self-test → `ok` | < 1 s |
| `python3 verify_SC_lemmas.py` | lemmas behind Theorem SC, p = 3,5,7,11,13 → `all assertions passed` | 10 s |
| `python3 test_theorem_n2.py` | W(D) ≠ ∅ and the proof mechanism on structured/random D, p ≤ 13 | 6 s |
| `python3 criterionA_n2.py q m trials [seed]` | fibre criterion, n = 2, brute force, e.g. `3 4 200` → `viol: 0` | < 1 s |
| `python3 criterionA_n3.py p trials [m]` | criterion for n = 3; `criterionA_n3.py 2 0` = exhaustive over all {0,A,B} ⊂ M₃(F₂) → `{'col': 130158, 'row only': 147}` | 70 s |
| `python3 bad_multisets.py q m` | bad multisets from the definition (q = 2,3,4) | < 1 s for small m |
| `python3 bad_J_prime.py p m` | all multisets with F_P ∈ J (p prime); `5 8` → 74025 | minutes |
| `bad_search p m` (C) | normalised exhaustive search, Theorem SC for p ≤ 7; `bad_search 5 8` → light bad 0 | < 1 s (p = 5); longer for p = 7, m = 12 |
| `python3 light_bad_q4.py` | q = 4: light bad multisets = 48 affine hyperovals | < 1 s |
| `python3 affine_hull_test.py` | the zero function lies in the affine hull of {f_D} | 8 s |
| `python3 lp_covering_bilinear.py` (needs scipy) | Delsarte-type LP bound, Table of the note (LP bound = q+1 for n = 2) | 1 s |

Logs: `logs/polynomial_method/` (same names, `.log`). In the LP log/script output the column
"known kappa" shows `?` where the value was not known to the script; the note's table gives the
current values.

### Tested here

All commands above marked with a time were re-run from inside this repository; outputs agreed
with the stored logs. Not re-run (long): `bad_J_prime.py 5 8`, `bad_search 7 12`, the
15-minute SAT runs of the t-fold tables (`tf.py check` for (2,4) t = 3, 5 and (2,5) t = 2).

## References

- [DS1] D. Dolžan, R. Škrekovski, Domination versus covering in total graphs of finite rings,
  manuscript (2026).
- [DS2] D. Dolžan, R. Škrekovski, Covering 2×2 matrices over finite fields by translates of the
  singular matrices, manuscript (2026).
