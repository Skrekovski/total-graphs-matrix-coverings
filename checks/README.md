# Checks of statements of Paper II

Paper II: D. Dolžan, R. Škrekovski, *Covering matrix rings over finite fields by translates of the singular matrices* (manuscript in preparation).

Paper II proves κ(M₂(F_q)) ≥ 2q − q/p for q = p^h, so κ(M₂(F_p)) = 2p − 1 for every
prime p. Its proof is computer-free. The scripts in this folder are numerical
sanity checks of the key lemmas and of the sharpness remark. None of them is
needed for the proof.

Notation (as in Paper II, Section 5): a covering with m = q + k members gives, in a
plane ρ_a through L, a weight function n on AG(2,q) (the trace points). Its Rédei
form is H(λ) = ∏_P ⟨λ,P⟩^{n(P)}. The planar conditions are:

* (O): Lemma 5.1. Every parallel class is k-lacunary.
* (F): Lemma 5.2. The pencil at an empty point on a free line is k-lacunary.

| script | statement checked | what it does |
|---|---|---|
| `digit_lemma.py` | Lemma 5.4 (digit lemma) | For q = 4, 8, 16, 9, 27, 5, 25, 7, 49, 11, 13 and every 0 ≤ k ≤ q−2, searches exhaustively for an interior exponent vector β (\|β\| = q+k, all β_i ≤ q−1) with no α ≤_p β and k < \|α\| < q. Confirms that none exists for k ≤ q − q/p − 1. For h ≥ 2, one exists already at k = q − q/p (sharpness). |
| `planar_bruteforce.c` | Proposition 5.5 (planar bound), q = p prime | Enumerates all weight functions of total weight m on AG(2,p) that satisfy (O) and (F). Checks that each has at most k+1 occupied points. |
| `planar_bruteforce_gf.py` | Lemma 5.3 and Proposition 5.5, any small q | An independent implementation in the Hasse-coefficient form of Lemma 5.3. For every solution it records N (number of occupied points) and whether H ∈ (λ₀^q, λ₁^q, λ₂^q). |
| `check_derivative.py` + `xb.py` | Lemma 5.3 for the Baer configuration X_B (q = 9, m = 15, k = 6) | X_B satisfies all pencil conditions (no violation on 91 lines) but has 15 > k+1 points. This is the q = 9 example in the remark after Corollary 5.7. The auxiliary "Prop. 3" check is a stronger variant that the paper does not use. |
| `xb_monomials.py` | remark after Corollary 5.7 | Expands H for X_B. H ∉ (λ_i^9). The single interior monomial λ^{(6,3,6)} has base-3 digit sums (B₀,B₁) = (0,5), so the digit lemma fails exactly at k = q − q/p = 6. |

## Reproduction

Run from inside this folder. Python needs only the standard library.

```
python3 digit_lemma.py                       # < 1 s
python3 xb_monomials.py                      # < 1 s
python3 check_derivative.py 9 "$(python3 xb.py)"   # 1 s
cc -O3 -o planar_bruteforce planar_bruteforce.c
./planar_bruteforce 5 7                      # 0.7 s
./planar_bruteforce 5 8                      # 2.3 s
./planar_bruteforce 7 8                      # 3.5 min
python3 planar_bruteforce_gf.py 3 4          # < 1 s
python3 planar_bruteforce_gf.py 4 5          # < 1 s
python3 planar_bruteforce_gf.py 4 6          # 2 s  (q = 4 hyperovals)
python3 planar_bruteforce_gf.py 5 7          # 42 s
```

On macOS a freshly compiled binary may need `codesign -f -s - planar_bruteforce`.

## Expected output

The outputs are in `logs/`:

* `digit_lemma.log`: every line reads `lemma holds ...: True`. The least k with a
  surviving interior monomial is q − q/p for h ≥ 2, and `None` for primes.
* `planar_bruteforce_c.log` (p = 5, m = 7, 8; p = 7, m = 8): all solutions have N ≤ k+1.
  The p = 5 histograms are N ∈ {1,2,3} and N ∈ {1,...,4}. For p = 7, m = 8 they are
  N ∈ {1,2}. No `COUNTEREXAMPLE` line appears.
* `planar_bruteforce_gf.log`:
  * q = 3, m = 4 and q = 4, m = 5: the theorem applies, and there are 0 counterexamples.
  * q = 4, m = 6 (k = 2 = q − q/p, so the theorem does not apply): there are 48
    solutions with N = 6 > k+1 and H ∉ (λ_i^q). These are the affine hyperovals of the
    remark after Corollary 5.7.
* `check_derivative_XB.log`: `Theorem 1 violations (free v): 0`.
* `xb_monomials.log`: one interior monomial, with digit sums (0, 5).

Tested with Python 3.14.2 and Apple clang 12.0.0 (arm64).
