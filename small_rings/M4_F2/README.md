# kappa(M_n(F_2)) = n + 1 for n = 2, 3, 4

## Statement

kappa(M_2(F_2)) = 3, kappa(M_3(F_2)) = 4 and kappa(M_4(F_2)) = 5. Since
gamma = kappa in characteristic 2 and the canonical covering
{0, E_11, ..., E_1n} is a total dominating set, also
gamma(tau(M_n(F_2))) = gamma_t(tau(M_n(F_2))) = n + 1 for n = 2, 3, 4.
In rank-metric language, K_R(2^4, 4, 3) = 5 (the tables of Gadouleau and Yan
give 3 <= K_R(2^4,4,3) <= 5). These values are beyond the papers and support the
conjecture kappa(M_n(F_q)) = n(q-1)+1.

## Method for n = 4 (`binary_search.cpp`)

Matrices are 16-bit masks (row-major), addition is XOR. It suffices to exclude
coverings with at most four members (enlarge smaller sets). Let r be the largest
rank of a difference of two members; translate and apply X -> PXQ so that two
members are 0 and B = diag(I_r, 0), and all differences have rank <= r. The
admissible third members C (rank C <= r, rank(C + B) <= r) are split into orbits
under transvection generators of the stabiliser {(P,Q): PBQ = B} (which fixes 0
and B); there are 4, 16, 41, 34 orbits for r = 1, 2, 3, 4 (95 in all). For each
orbit representative C the program lists invertible "witness" matrices X with
X, X + B, X + C invertible, until no admissible fourth member d with X + d
singular for all witnesses remains. The witnesses form the certificate.

`verify_certificate.py` checks the certificate independently: determinants from
the Leibniz formula (mod 2), ranks from explicit column spans, the group action
by full matrix products, orbit closure and orbit sizes recomputed, every orbit
of admissible third members represented exactly once, and for each record that
no admissible fourth member covers all witnesses. It also checks that the
canonical 5-set covers M_4(F_2).

## Method for n = 2, 3 (`bruteforce_n23.py`)

Brute force over all sets {0} u S, |S| = n - 1 (translation invariance), with
determinants from the Leibniz formula; the canonical (n+1)-set covers and is a
total dominating set. (`binary_search` run with n = 2, 3 only finds coverings
with at most four members, which are not optimal there.)

## Reproduction

```
c++ -O3 -std=c++17 binary_search.cpp -o binary_search
./binary_search 4 certificate.json          # < 1 s; output = logs/search_n4.log
cmp certificate.json certificate_M4F2.json  # identical
python3 verify_certificate.py certificate_M4F2.json   # about 4 s; output = logs/verify_certificate.log
python3 bruteforce_n23.py                   # < 1 s;  output = logs/bruteforce_n23.log
```

Expected final lines:
```
NO COVER WITH AT MOST FOUR CENTRES; checked_C_orbits=95
VERIFIED: kappa(M_4(F_2)) = gamma = gamma_t = 5; no cover with <=4 centres.
kappa(M_2(F_2)) = 3, kappa(M_3(F_2)) = 4: OK
```

Tested with Apple clang 12 and Python 3.14.2 (standard library only).
