# Covering matrix rings by translates of the singular matrices: supplementary material

This repository holds supplementary material for two manuscripts by D. Dolžan and R. Škrekovski
(both in preparation):

* **Paper I:** *Domination versus covering in total graphs of finite rings*.
* **Paper II:** *Covering matrix rings over finite fields by translates of the singular matrices*.

The manuscripts themselves are not included. Statement numbers such as "Paper II, Thm 1.2"
refer to the current versions of the manuscripts.

Let κ(M_n(F_q)) be the least number of additive translates of the set of singular matrices
that cover M_n(F_q). Equivalently, it is the least size of a set D such that every matrix X has
some d ∈ D with X + d singular. It is also the least size of a rank-metric covering code of
n×n matrices with covering radius n−1. The canonical set {0} ∪ {xE_{1j}} gives
κ(M_n(F_q)) ≤ n(q−1)+1, and we conjecture that equality holds (Paper II, Conjecture 1.1). Paper I relates κ to the
domination number γ and the total domination number γ_t of the total graph τ(M_n(F_q)).
Paper II proves κ(M₂(F_q)) ≥ 2q − q/p for q = p^h, and hence κ(M₂(F_p)) = 2p − 1.

The material here goes beyond the papers in three ways: exact values for q = 8 and q = 9,
values for small rings, and further lower bounds. It also includes numerical checks of
statements in the papers.

## Contents

| folder | main statement | type | supports / relation to the papers |
|---|---|---|---|
| [`q8_kappa15/`](q8_kappa15/) | **κ(M₂(F₈)) = γ = γ_t = 15** | computer-free proof (note, 9 pp.) with a script that re-checks all numerical constants | beyond the papers; settles q = 8, which Paper II leaves open (2q − q/p = 12) |
| [`q9_kappa17/`](q9_kappa17/) | **κ(M₂(F₉)) = 17**, hence γ(τ(M₂(F₉))) = 16 | computer-assisted proof (note, 9 pp.): SAT-decided planar model (252 cases), ALLSAT and canonisation (9 classes), exact linear-algebra certificates for the lifting step, independent re-checks | beyond the papers; settles q = 9, where Paper II gives ≥ 15; uses Paper I, Thm 1.1(b) for γ |
| [`small_rings/`](small_rings/) | γ, κ, γ_t of τ(M₂(F_q)) for q ≤ 5; κ(M_n(F₂)) = n+1 for n ≤ 4; κ(M₃(F₃)) = γ(τ(M₃(F₃))) = 7; κ(M₃(F₄)) ∈ {9,10} | exhaustive searches with symmetry reduction, SAT, certificates with independent verifiers | independent checks of Paper I, Thm 1.1, Thm 1.2, Ex. 3.6, Lemmas 5.1–5.2, and of Paper II, Cor. 4.3; the n ≥ 3 values are beyond the papers |
| [`bounds/`](bounds/) | κ(M₂(F_q)) ≥ b(q)+1 (q ≥ 7); ≥ (√7−1)q − O(1); ≥ c₀q − O(1) with c₀ ≈ 1.6673; t-fold coverings; a second proof of κ(M₂(F_p)) = 2p − 1 via the Combinatorial Nullstellensatz | three notes (9, 7, 9 pp.) with scripts | not in the papers; for q = 2^h ≥ 16 the c₀q bound is the best known |
| [`checks/`](checks/) | digit lemma, planar bound, Baer and hyperoval sharpness examples | short exhaustive or numerical checks | Paper II, Lemmas 5.3–5.4, Prop. 5.5, and the remark after Cor. 5.7 |

Each folder has a README. It gives the exact statement, the files that certify each step,
the reproduction commands, the expected output and the runtimes. The mathematical notes are in
`note/` or `notes/` as LaTeX source and compiled PDF.

## Material by paper

### Paper I: *Domination versus covering in total graphs of finite rings*

Independent checks only; the proofs in Paper I do not depend on them.

| Statement in Paper I | Files |
|---|---|
| Thm 1.1(a),(c) and the table at the end of Section 4: γ, κ, γ_t of τ(M₂(F_q)), q ≤ 5 | `small_rings/M2_small_q/m2_parameters.py`, `run_domsearch_n2.sh`, `logs/` |
| Example 3.6: two commutative rings of order 9 | `small_rings/M2_small_q/small_commutative_rings.py` |
| Lemma 5.1 (coincidence) and Lemma 5.2 (restricted sum) | `small_rings/paper1_lemma_checks/check_pair_lemma.py`, `check_sum_lemma.py`, `check_sum_n2.py`, `run_all.sh` |
| Thm 1.2 (γ = κ for n ≥ 3), instance M₃(F₃): γ = κ = 7 | `small_rings/M3_F3/` (`program_A/`, `program_B/`, `domination_check/`) |
| γ(τ(M₂(F₈))) = 15 and, with Thm 1.1(b), γ(τ(M₂(F₉))) = 16 | `q8_kappa15/note/kappa_M2_F8.pdf`, `q9_kappa17/note/q9_kappa17.pdf` |

### Paper II: *Covering matrix rings over finite fields by translates of the singular matrices*

| Statement in Paper II | Files |
|---|---|
| Lemma 5.4 (digit lemma) | `checks/digit_lemma.py` |
| Lemma 5.3 and Prop. 5.5 (planar bound), exhaustive for small q | `checks/planar_bruteforce.c`, `checks/planar_bruteforce_gf.py` |
| Remark after Cor. 5.7 (Baer and hyperoval examples) | `checks/xb.py`, `checks/xb_monomials.py`, `checks/check_derivative.py` |
| Section 2.4 (evidence): κ(M₂(F₈)) = 15 | `q8_kappa15/` (note + `scripts/q8_constants.py`, `scripts/pg28_blocking_bound.py`) |
| Section 2.4: κ(M₂(F₉)) = 17 | `q9_kappa17/` (`note/`, `planar/`, `classes/`, `lift_linear/collision_certificates.json`, `lift_sat/`, `independent_checks/`) |
| Section 2.4: κ(M₃(F₃)) = 7, κ(M₄(F₂)) = 5, κ(M₃(F₄)) ≥ 9 | `small_rings/M3_F3/`, `small_rings/M4_F2/` (`certificate_M4F2.json`, `verify_certificate.py`), `small_rings/M3_F4/` |
| Further bounds, second proof for primes, t-fold coverings | `bounds/notes/lower_bounds_M2.pdf`, `bounds/notes/polynomial_method.pdf`, `bounds/notes/t_fold_coverings.pdf` |

## Software

The computations were run on an Apple arm64 laptop (macOS) with:

* Python 3.14.2;
* python-sat (PySAT) 1.9.dev25, with the bundled SAT solvers CaDiCaL 1.5.3 (`cadical153`),
  Kissat 4.0.4 (`kissat404`) and Glucose 4;
* numpy 2.5.5;
* scipy 1.12 (from SageMath 10.5) for one LP script in `bounds/`; SageMath is not otherwise needed;
* Apple clang 12.0.0 for C/C++ (`-O3`). On macOS a freshly compiled binary may need an ad-hoc
  signature: `codesign -f -s - <binary>`;
* pdflatex (TeX Live) for the notes.

To install: `python3 -m venv venv && venv/bin/pip install python-sat numpy` (and `scipy` if needed).
Many scripts use only the Python standard library. No compiled binaries are included.

## Reproduction and runtimes (overview)

* **Quick checks (seconds to a few minutes).** These include:
  * all scripts in `checks/` and `q8_kappa15/scripts/`;
  * the q = 9 lifting certificates (`q9_kappa17/lift_linear/`, a few seconds);
  * single planar cases for q = 9 (about 10 s to 20 min each);
  * the small-ring searches except those listed below;
  * the bound tables.

  They were re-run from inside this repository while it was assembled, and the results agree
  with the stored logs.
* **Long computations, not re-run here; logs included:**
  * the full q = 9 planar run: 252 cases, about 98 CPU-hours with CaDiCaL;
  * the SAT lifts for q = 9: 1.6–12.9 h per class, redundant with the linear certificates;
  * the M₃(F₄) search with m = 8: about 6 CPU-hours;
  * M₃(F₃) with r = 3: 6–20 min.

## Status and limitations

* **q = 9.** The 249 UNSAT answers of the planar run come from CaDiCaL without DRAT/LRAT
  proofs. A second full run with Kissat on the identical model was still in progress when this
  material was assembled. 179 of the 252 cases have been decided by both solvers, with no
  disagreement; see `q9_kappa17/README.md`. All nine lifting classes are excluded by exact
  linear-algebra certificates, and independently by exhaustive enumeration in C. Seven of them
  are also excluded by SAT.
* **M₃(F₄).** The case of 9 members is open, so κ(M₃(F₄)) ∈ {9, 10}.
* **Small rings.** Searches that rest on stored logs and were not repeated here are marked in
  the folder READMEs.

## License

The code, data, certificates and logs are under the MIT License (see `LICENSE`). The texts of
the mathematical notes (`*.tex`, `*.pdf`) and the READMEs are under CC BY 4.0.

## Citation

If you use this material, please cite the two papers above (D. Dolžan, R. Škrekovski, 2026).
