# κ(M₂(F₉)) = 17

**Statement.** Let κ(M₂(F_q)) be the least number of additive translates of the set of
singular matrices that cover M₂(F_q). Then

> **κ(M₂(F₉)) = 17** (computer-assisted), hence γ(τ(M₂(F₉))) = 16 and γ_t(τ(M₂(F₉))) = 17.

The upper bound comes from the canonical covering {0} ∪ {xE₁ⱼ}. The equalities for γ and γ_t follow from
D. Dolžan, R. Škrekovski, *Domination versus covering in total graphs of finite rings*, Thm. 1.1(b) and Prop. 3.1:
for odd q, γ(τ(M₂(F_q))) = min{κ, 2q−2} and κ ≤ γ_t ≤ 2q−1.
The companion paper *Covering 2×2 matrices over finite fields by translates of the singular matrices*
(Thm. 1.2, Thm. 5.6) gives only κ(M₂(F₉)) ≥ 15. Its concluding remarks say that q = 9 needs an argument
across several planes. This folder supplies that argument, for q = 9 only.

The full mathematical argument, with all lemmas and proofs, is in **`note/q9_kappa17.pdf`** (source `note/q9_kappa17.tex`).
Lemma numbers below refer to that note.

## Chain of the proof

A covering with fewer than 16 elements can be padded to one with 16 elements, so it suffices to exclude m = 16.
Coverings are viewed as sets of m lines of PG(3,9) skew to a fixed line L (note, §2).

| Step | Claim | Mathematical input | Certificate / program |
|---|---|---|---|
| 0 | Some plane ρ ⊃ L has E_ρ ≤ 1, i.e. at most one double point and no point of higher multiplicity | Thm 4.6(d), from Lemmas 4.1–4.4 and Thm 4.5; Baer lemma 3.4(iv) gives μ ≤ 4 | proof only (no computation) |
| 1 | In such a plane μ_ρ solves the planar model PM(9,16; E≤1, μ≤4): conditions (A),(O),(F),(P),(T),(S). After the symmetry reduction (R) this gives 252 cases. Only cases 20, 56, 71 are satisfiable | Thm 3.2 (A), Thm 3.3 (O), Lemma 5.1 (F), Lemma 5.2 (P,T,S), Prop. 5.4, profile lists in §5 | `planar/` (SAT, CaDiCaL 1.5.3; second solver Kissat 4.0.4) |
| 2 | All solutions of cases 20, 56, 71 (64 + 64 + 24) fall into 9 classes modulo AΓL(2,9) | exact ALLSAT; canonical form under the full group of order 933 120 | `classes/` |
| 3 | None of the 9 classes lifts to a covering, so no covering with 16 elements exists | Lemma 6.2 (next-to-leading fibre lemma), Lemma 6.3 (line-collision lemma); lifting reduction Cor. 6.1 | `lift_linear/` (exact certificates). Independent confirmations: `lift_linear/exact_lift.c`, `independent_checks/lift_linear_recheck/`, and SAT lifts in `lift_sat/` (7 of 9 classes) |

Literature used: the Jamison / Brouwer–Schrijver affine blocking bound; Bruen's theorem (Baer subplanes);
Pambianco–Storme (no minimal blocking 14-set in PG(2,9), and the list of 15-sets); and the missing-point lemma and
lacunary theorem of the companion paper.

## Folder layout

```
note/                      q9_kappa17.tex, q9_kappa17.pdf   -- the mathematical note
planar/                    step 1
  G2_q9_planar_sat.py      SAT encoding of PM(q,m) (options P,T,S,O,F,R; env CASE, EMAX, ALLSAT)
  profiles_relax17.txt     profile list used: s=13 (Baer), s=15 (3 profiles), s=16 (12 profiles), s=17 (all 156 candidate partitions, a sound superset)
  run_planar.sh            driver for all 252 cases (resumable)
  profiles/                G2_q9_bsprof.py (SAT enumeration of profiles of minimal blocking sets) + logs s=13,14,15,16;
                           G2_q9_profiles_q4.txt, _q5.txt (profile lists for the small-q control runs)
  logs/relaxE1_cadical/    case0..case251.log -- the run used for the proof (249 UNSAT, SAT: 20, 56, 71)
  logs/relaxE1_kissat/     second-solver re-run, identical model (see "Status of the Kissat re-run")
  logs/validation_and_m13_m14.log   control runs: PM(5,8), PM(7,11), PM(4,6) and PM(9,13), PM(9,14) all UNSAT; positive controls
classes/                   step 2
  case{20,56,71}_allsat.log, case*_all.txt     exact enumerations (64, 64, 24 solutions; "complete")
  G2_q9_canon.py, case*_canon.log, case*_classes.txt   reduction modulo AΓL(2,9)
  case20_class{A,B}.txt, case56_class{1..5}.txt, case71_class{1,2}.txt   the nine class representatives (multisets of first columns)
lift_linear/               step 3 (the certificate)
  linear_lift.py           field F_9 and the linear equations of Lemma 6.2
  build_cases.py           writes cases.dat (normalised kernels of the nine classes)
  collision_certificates.py -> collision_certificates.json, collision_certificate_results.txt
  validate.py              field axioms, positive controls (24 genuine 17-coverings), coefficient comparisons, one Python enumeration -> validation.txt, controls.dat
  exact_lift.c             exhaustive enumeration of every normalised kernel -> exact_lift_results.txt, positive_control_results.txt
  linear_lift_results.jsonl  ranks and kernel bases (output of linear_lift.py)
lift_sat/                  independent SAT confirmation of step 3
  G2_q9_lift_sat.py, G2_q9_lift_sat_m16.py   exact lifting encodings (with redundant constraints A,O,P,E,e,J,X,D,V; see header comments)
  G2_q9_lift_m16_validate.py, check_covering_bf.py   validation of the redundant constraints; brute-force covering checker
  logs/                    7 lifting runs, all UNSAT; validate_full.log ("ALL VALIDATION TESTS PASSED")
independent_checks/
  lift_linear_recheck/     indep_check.py, sanity2.py (+ outputs): re-derivation of step 3 without shared code
  planar_recheck/          ref_planar.py (+ perturb_part.py, assume_part.py, planar_assume.py), bf_q4.py, bf_q5.py,
                           bsprof_glucose.py and their outputs; kissat_sample_logs/ + kissat_summary.txt (earlier second-solver sample)
```

The field F₉ = F₃[i], i² = −1, is coded as a + 3b ↔ a + bi in all programs. A weight function / first-column multiset is written
`[((x,y), multiplicity), ...]`.

## Software

Results were produced and re-checked with:
- Python 3.14.2, python-sat (PySAT) 1.9.dev25 with the bundled solvers CaDiCaL 1.5.3 (`cadical153`) and Kissat 4.0.4 (`kissat404`),
  Glucose 4 (`glucose4`, profile cross-check), numpy 2.5.5 (needed only by `classes/G2_q9_canon.py` and `independent_checks/planar_recheck/`);
- Apple clang 12.0.0 (`cc -O3`) for `exact_lift.c`; on macOS a freshly built binary may need `codesign -f -s - <binary>`.
- The scripts in `lift_linear/` and `independent_checks/lift_linear_recheck/` use only the Python standard library.

Below, `python3` is any interpreter that has `python-sat` and `numpy` installed (`pip install python-sat numpy`).

## How to verify

All commands are run from inside `q9_kappa17/`. Timings were measured on an Apple-silicon laptop.

### Step 3: exact certificates (< 1 s each, standard library only)

```sh
cd lift_linear
python3 build_cases.py              # rewrites cases.dat (identical to the stored file); prints "normalized dimension 7/5" per class
python3 collision_certificates.py   # rewrites collision_certificates.json; last line:
                                    #   ALL NINE CLASSES EXCLUDED BY LINEAR ALGEBRA AND LINE COLLISIONS
python3 validate.py                 # last line: ALL VALIDATION TESTS PASSED   (same as validation.txt)
python3 linear_lift.py > /tmp/ll.jsonl && diff /tmp/ll.jsonl linear_lift_results.jsonl
cc -O3 -o /tmp/exact_lift exact_lift.c && /tmp/exact_lift cases.dat     # 0.4 s; "coverings=0" for all nine classes
/tmp/exact_lift controls.dat        # positive controls: "coverings=1" for each of the 24 genuine 17-coverings
cd ..
python3 independent_checks/lift_linear_recheck/indep_check.py   # < 1 s; ends with INDEPENDENT CHECK PASSED
(cd independent_checks/lift_linear_recheck && python3 sanity2.py)  # equations hold on 40 covered fibres, fail on 40 random ones
```
`build_cases.py`, `collision_certificates.py` and `validate.py` overwrite their output files in `lift_linear/` with identical content.
All these outputs were reproduced byte for byte when this folder was assembled.

### Step 2: classification (about 20 s per case)

```sh
cd classes
python3 G2_q9_canon.py 9 case71_all.txt > /tmp/c71.txt && diff /tmp/c71.txt case71_classes.txt
#   stderr: group order 933120 / class: 16 solutions, stabiliser order 3 / class: 8 solutions, stabiliser order 6
python3 G2_q9_canon.py 9 case20_all.txt     # 2 classes (48 + 16)
python3 G2_q9_canon.py 9 case56_all.txt     # 5 classes (16, 8, 16, 16, 8)
```
To regenerate an ALLSAT file (case 20: about 11 min):
`CASE=20 EMAX=1 ALLSAT=/tmp/case20_all.txt python3 ../planar/G2_q9_planar_sat.py 9 16 ../planar/profiles_relax17.txt PTSOFR -1 cadical153 4`.

Independent re-check of the orbit reduction, ALLSAT sets and classes (about 2 min including the pencil family, which is cached in the
system temporary directory; override with `FAMCACHE=...`):
```sh
python3 independent_checks/planar_recheck/ref_planar.py orbits   # 252 orbits; compare with independent_checks/planar_recheck/orbits.out
python3 independent_checks/planar_recheck/ref_planar.py          # output as in independent_checks/planar_recheck/ref_planar_output.txt
```

### Step 1: the planar model

One case (case 0: about 12–80 s of solving, plus about 1 min to build the model with 2.47 M variables and 24.5 M clauses):
```sh
cd planar
CASE=0 EMAX=1 python3 G2_q9_planar_sat.py 9 16 profiles_relax17.txt PTSOFR -1 cadical153 4
#  ... vars=2474080 clauses=24491072
#  RESULT q=9 m=16 options=PTSOFR Jmax=-1: UNSAT (...)
```
All 252 cases (resumable): `PYTHON=python3 sh run_planar.sh cadical153 /tmp/run_cadical 4`.
In the stored logs one case takes between 32 s and 4.3 h; the total solving time is about 98 CPU-hours (plus about 1 min of model building per case).
Compare each RESULT line with `logs/relaxE1_cadical/caseN.log`. The model size printed on the `vars=… clauses=…` line identifies the
model exactly. EMAX is not printed, but the variable and clause counts determine it.

Small-q controls of the planar encoding against brute force. These scripts write scratch files `out.txt`/`out5.txt` in the current directory:
```sh
cd /tmp && python3 <path>/q9_kappa17/independent_checks/planar_recheck/bf_q4.py 2      # 15 s; every line "equal=True"
```
The profile lists: `python3 planar/profiles/G2_q9_bsprof.py 9 16` (about 13 min) reproduces `planar/profiles/bsprof_9_16.log`
(12 profiles, "DONE").

### SAT confirmation of step 3 (long; not needed for the proof)

```sh
cd lift_sat
python3 G2_q9_lift_sat_m16.py 9 16 ../classes/case56_class2.txt AOPEeJXDV cadical153   # 1.6 h, UNSAT; 5.1 M vars, 24.6 M clauses
python3 G2_q9_lift_m16_validate.py quick      # validation of the redundant constraints; the q=4,5 tests finish in about 5 min, the q=9 part takes longer (full log: logs/validate_full.log)
```
Stored runs (`lift_sat/logs/`), all UNSAT: case20 A (5.9 h), case20 B (12.9 h), case56 class 1 (Kissat, 10.2 h),
class 2 (1.6 h), class 3 (3.6 h), class 5 (4.0 h), case71 class 1 (6.1 h). The Kissat runs for case56 class 4 and case71 class 2
were stopped before finishing and are not included. These two classes are excluded by the certificates of step 3,
as are all nine.

## Status of the Kissat re-run of step 1

The proof uses the CaDiCaL run in `planar/logs/relaxE1_cadical/`, which is complete: 252/252 cases, 249 UNSAT and 3 SAT.
When this folder was assembled, a second complete run with Kissat 4.0.4 on the identical model was still in progress.
Its logs are in `planar/logs/relaxE1_kissat/`; only logs with a RESULT line were copied. Cases 0–169 were decided:
167 UNSAT and 3 SAT (20, 56, 71), all agreeing with CaDiCaL.
An earlier Kissat sample (`independent_checks/planar_recheck/kissat_sample_logs/`, `kissat_summary.txt`) also agrees on cases
174, 180, 186, 192, 198, 228, 246, 250 and 251. In total 179 of 252 cases have been decided by both solvers, with no disagreement.

## Limitations (stated honestly)

- The 249 UNSAT answers of step 1 rest on CaDiCaL, without DRAT/LRAT proof certificates. The second-solver confirmation
  is partial (179/252 cases; see above).
- The encodings of (P), (T), (S) in `G2_q9_planar_sat.py` were checked by code review, on the accepted solutions, and against
  exhaustive small-q enumerations. The near-miss tests of `independent_checks/planar_recheck/assume_*.log` did not produce
  configurations rejected *only* by P/T/S. The encodings of (A), (O), (F), (R) and E_ρ ≤ 1 were tested against an independent checker
  (27 000 agreements, no disagreement).
- The profile list for s = 16 rests on a SAT enumeration, confirmed with two solvers (CaDiCaL, Glucose 4). The list for s = 15 agrees
  with Pambianco–Storme.
- Step 3 does not depend on any SAT solver.

## Sizes

About 6 MB in total. Most of it is the planar logs: `planar/logs/relaxE1_cadical` about 3.0 MB and `relaxE1_kissat` about 2.0 MB.
Every case log starts with the full profile list.
