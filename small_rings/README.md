# Small rings: exact values by computer

Computational results on kappa(M_n(F_q)) (least size of a singular-sum covering
set), gamma (domination number) and gamma_t (total domination number) of the
total graph tau(M_n(F_q)) for small n and q, together with numerical checks of
two lemmas of paper I.

Paper I: D. Dolžan, R. Škrekovski, *Domination versus covering in total graphs
of finite rings*. Paper II: D. Dolžan, R. Škrekovski, *Covering 2x2 matrices
over finite fields by translates of the singular matrices*.

| ring | result | method | folder | runtime | relation to the papers |
|---|---|---|---|---|---|
| M_2(F_q), q = 2,3,4,5 | (gamma, kappa, gamma_t) = (3,3,3), (4,5,5), (7,7,7), (8,9,9) | SAT with symmetry normalisation (q <= 4); exhaustive search `domsearch` (q <= 5) | `M2_small_q/` | 2.5 min (SAT), 6 s (search) | independent check of paper I, Thm 1.1(a),(c), Ex. 3.6; paper II, Cor. 4.3, Thm 1.2 |
| Z/9Z, F_3 x F_3 | (3,3,4), (2,3,3) | brute force | `M2_small_q/` | < 1 s | check of paper I, Ex. 3.6 |
| M_2(F_2), M_3(F_2) | kappa = 3, 4 | brute force | `M4_F2/` | < 1 s | beyond the papers |
| M_4(F_2) | kappa = gamma = gamma_t = 5 | orbit search + certificate with independent verifier | `M4_F2/` | < 1 s search, 4 s verification | beyond the papers |
| M_3(F_3) | kappa = 7 | two independent exhaustive searches | `M3_F3/` | about 6 min and 20 min (r = 3), seconds otherwise | beyond the papers; supports Conjecture 1.1 of paper II |
| M_3(F_3) | gamma = 7 | exhaustive search, non-covering dominating sets | `M3_F3/domination_check/` | about 30 min | consistent with paper I, Thm 1.2 |
| M_3(F_4) | kappa >= 9 (so kappa in {9,10}) | slice normal form + exhaustive search | `M3_F4/` | 5 s (m = 7), about 6 CPU-hours (m = 8) | beyond the papers |
| — | paper I, Lemmas 5.1, 5.2 | random numerical tests | `paper1_lemma_checks/` | seconds | sanity checks |

Each folder has a README with the exact statement, the method and the argument
why the symmetry reductions are sound, reproduction commands, expected output
and runtimes. Logs of the original runs are in the `logs/` subfolders.

## Software

* Python 3.14.2, python-sat 1.9.dev25 (CaDiCaL 1.5.3), numpy 2.5.5.
* C/C++: Apple clang 12.0.0, `-O3`, Apple arm64. On macOS a freshly compiled
  binary may need an ad-hoc signature: `codesign -f -s - <binary>`.
* Compiled binaries are not included; build them as described in each README.

## Tested here

Quick runs repeated from this folder (results agree with the logs):
`M2_small_q/` all three scripts; `M3_F3/` cov m = 6 with r = 1, 2 and the
m = 7 control, chk4 m = 6 R = 2 and m = 5 R = 3, the n = 2 comparison `cmp2.py`,
domsearch Part A m = 5 and the n = 2 runs; `M4_F2/` full search, certificate
regeneration (byte-identical) and verification, n = 2, 3 brute force;
`M3_F4/` m2count (q = 4, k = 6), m2class (q = 3, k = 5; q = 4, k = 7) and mkcfg (q = 4, m = 7, 8:
identical files), obnf m = 7 (all) and m = 8 (configurations 300-301);
`paper1_lemma_checks/` all. The long runs (M_3(F_3), r = 3; domination Part A,
m = 6; M_3(F_4), m = 8) were not repeated.
