# kappa(M_3(F_4)) >= 9

## Statement

M_3(F_4) has no singular-sum covering set with at most 8 elements. Hence
9 <= kappa(M_3(F_4)) <= 10 (the upper bound is the canonical covering; the
conjectured value is 3(q-1)+1 = 10). Monotonicity in n (paper II, Theorem 6.1)
gives only kappa(M_3(F_4)) >= kappa(M_2(F_4)) = 7. Since gamma = kappa in
characteristic 2, also gamma(tau(M_3(F_4))) >= 9. This result is beyond the
papers. The case of 9 members is open (see below).

As a by-product the classification programs re-derive kappa(M_2(F_4)) = 7
(no dominating set of 6 points in the rank-distance graph of M_2(F_4)).

The proof uses only Jamison's theorem (Brouwer-Schrijver), the Schur-complement
identity below and exhaustive computation.

## Method: slice normal form (`obnf.c`)

(a) Let D cover M_3(F_q) with m = |D| <= 3(q-1). The m points D e_3 of F_q^3
miss some affine plane phi(p) = mu (Jamison, Brouwer-Schrijver). Applying
X -> PXQ + C with P having last row phi and C = -mu E_33, every member has
corner d_33 = t != 0.

(b) Write d = [[A, c], [r, t]] and put u = 1/t, gamma = c/t, rho = r/t,
sigma = c r / t - A (a bijection d <-> (sigma, gamma, rho, u)). For
X = [[Z, x], [y, 0]] (the hyperplane X_33 = 0, split into q^4 cosets (x, y)),
the Schur complement gives

    det(X + d) = t * det(Z - P_d(x, y)),   P_d(x, y) = sigma + gamma y + x rho + u x y.

So in every coset (x, y) the m points P_d(x, y) dominate M_2(F_q): every Z has
some P with rank(Z - P) <= 1.

(c) The base coset (0,0) gives the sigma-configuration {sigma_d}, a dominating
m-multiset of M_2(F_q). The maps sigma -> G sigma H + Z, transposition and
Frobenius lift to symmetries of M_3(F_q) preserving the normal form, so
sigma-configurations are needed only up to this group.

(d) P = [[I, a], [0, p]], Q = [[I, 0], [b, p']] fix sigma and act by
gamma -> (gamma + a)/p, rho -> (rho + b)/p', t -> p p' t; hence member 0 can be
taken with (rho, gamma, u) = (0, 0, 1).

(e) Merge budget: a dominating multiset of M_2(F_4) has at least
kappa(M_2(F_4)) = 7 distinct points, so in every coset at most m - 7 points
coincide.

(f) Search for each sigma-configuration: stage R lists all rho-vectors such that
{sigma_d + x rho_d} dominates for every x (cosets (x, 0)); stage G the same for
gamma (cosets (0, y)); stage J is a joint DFS over the members with incremental
checks of the mixed cosets. Every complete assignment that passes all cosets of
the hyperplane X_33 = 0 is checked against all 4^9 matrices of M_3(F_4) with an
exact bitset of the singular matrices, and any covering would be re-verified by
direct determinants. All pruning steps are necessary conditions.

(g) Sigma-configurations: orbit representatives of dominating k-sets of M_2(F_q)
(`m2class.c`, normalised to contain {0, E11}, or {0, I} if no difference has
rank one, enumerated by DFS and canonicalised), completed to m-multisets by
duplicate points (`mkcfg.c`).

| ring | k | orbits of dominating k-sets | orbit-stabiliser sum equals total count |
|---|---|---|---|
| M_2(F_2) | 3, 4 | 2, 8 | 240, 1580 (= `m2count`) |
| M_2(F_3) | 5, 6, 7 | 4, 78, 2963 | 58 320, 7 687 872 |
| M_2(F_4) | 6 | 0 (so kappa(M_2(F_4)) = 7) | - |
| M_2(F_4) | 7, 8 | 14, 427 | 12 928 000 (= `m2count`) for k = 7 |

`m2count.c` counts dominating k-sets containing 0 without using the group;
`m2orbcheck.c` checks invariance of the canonical form under random group
elements and the orbit-stabiliser sums; `hypcheck.c` prints, for a given set,
the number of uncovered matrices in each hyperplane X_33 = s.

## Files

* `m2lib.h`: field and M_2 tables, symmetry group, canonical form.
* `m2count.c`, `m2class.c`, `m2orbcheck.c`, `mkcfg.c`: classification and configuration lists.
* `obnf.c`: the search. Usage `obnf q m cfgfile [first last]`; env `STOP=1`
  (stop at first covering), `MAXMERGE=k`, `NORANK1=1`, `STAR=1` (optional extra
  pruning by a star theorem; not used for the results below).
* `cfg/sets_q*_k*.txt` (orbit representatives), `cfg/cfg_q*_m*.txt` (sigma-configurations).
* `logs/`: run logs.

## Results and reproduction

```
cc -O3 -o m2count m2count.c;  cc -O3 -o m2class m2class.c
cc -O3 -o mkcfg mkcfg.c;      cc -O3 -o obnf obnf.c
./m2count 4 6                              # 0 dominating 6-sets: kappa(M_2(F_4)) = 7   (2 s)
./m2class 4 7 > sets_q4_k7.txt             # 14 orbits (identical to cfg/sets_q4_k7.txt)
./mkcfg 4 7 sets_q4_k7.txt > cfg_q4_m7.txt # 14 configurations (identical to cfg/cfg_q4_m7.txt)
./obnf 4 7 cfg/cfg_q4_m7.txt               # m = 7: 1091 hyperplane solutions, 0 coverings (5 s)
./obnf 4 8 cfg/cfg_q4_m8.txt 0 469         # m = 8: 0 coverings (about 6 CPU-hours; ranges can be split)
```
`cfg/sets_q4_k8.txt` was produced by `./m2class 4 8` (`logs/class_q4_k8.log`,
427 orbits, 3 min) and `cfg/cfg_q4_m8.txt` by
`./mkcfg 4 8 cfg/sets_q4_k7.txt cfg/sets_q4_k8.txt` (470 configurations: 427
dominating 8-sets and 43 7-sets with one point doubled; merge budget 1).

m = 8 logs: `run_q4_m8_a_part1.log` (configurations 0-5), `run_q4_m8_cfg6.log`
and `run_q4_m8_a2.log` (6-234), `run_q4_m8_b_part1.log` (235-254),
`run_q4_m8_b2.log` (255-469). All 470 indices occur and every line ends with
`coverings 0`; 25.7 million complete hyperplane solutions were checked on the
whole M_3(F_4) and rejected. Two program versions were used (the earlier one
for 0-5 and 235-254); they give identical hyperplane-solution counts on the
overlaps tested. Spot reruns with the included source (m = 7, all
configurations; m = 8, configurations 300-301) reproduce the logged
hyperplane-solution and covering counts (node counts may differ by a constant
between versions). `mkcfg` reproduces `cfg/cfg_q4_m8.txt` exactly.

Validation: q = 2, m = 3: no covering (kappa(M_3(F_2)) = 4); q = 2, m = 4:
coverings found and verified; q = 3, m = 6: no covering (`logs/val_q3_m6.log`,
88 configurations, 392 s; agrees with kappa(M_3(F_3)) = 7, see `../M3_F3`);
q = 3, m = 7 with `STOP=1`: a covering is found and verified
(`logs/val_q3_m7_stop.log`). The hyperplane X_33 = 0 alone decides nothing:
the canonical 10-covering minus one member, translated by E_33, covers it, and
its 2880 uncovered matrices lie in the other hyperplanes (`hypcheck`).

## m = 9 (open)

A 9-covering would fall in one of three classes according to the largest
number c <= 2 of coinciding slice points in a nondegenerate coset (c = 2:
123 configurations, `cfg/cfg_q4_m9_class2.txt`; c = 1: 2902 configurations,
`cfg/cfg_q4_m9_class1.txt`, run with `MAXMERGE=1`; c = 0: needs the
classification of dominating 9-sets of M_2(F_4), not generated). Only
configuration 0 of class 2 was run (0 coverings, 1062 s,
`logs/m9_c2_cfg0_nostar.log`). The estimated total cost is several hundred to
thousands of CPU-hours with this program.

Software: Apple clang 12 (`-O3`), arm64; on macOS freshly built binaries may
need `codesign -f -s - <binary>`.
