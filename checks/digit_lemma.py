#!/usr/bin/env python3
# digit_lemma.py -- exhaustive test of the digit lemma (Lemma 4.4 of the companion paper on 2x2 coverings).
# For q = p^h, 0 <= k <= q-2, call an exponent vector beta = (b0,b1,b2), |beta| = q+k, all b_i <= q-1, "interior".
# beta "survives" if there is NO alpha <=_p beta (digitwise in base p, in each coordinate) with k < |alpha| < q.
# Lemma: no interior beta survives if k <= q - q/p - 1.   (Sharpness: some interior beta survives for k = q - q/p, h >= 2.)
import sys, itertools
def digits(n,p,h): return [(n//p**t)%p for t in range(h)]
def survives(beta,p,h,q,k):
    # achievable |alpha| = sum_t a_t p^t with 0 <= a_t <= B_t,  B_t = sum of t-th digits
    B=[sum(digits(b,p,h)[t] for b in beta) for t in range(h)]
    ach={0}
    for t in range(h):
        ach={s+a*p**t for s in ach for a in range(B[t]+1)}
    return not any(k<s<q for s in ach)
for (p,h) in [(2,2),(2,3),(2,4),(3,2),(3,3),(5,1),(5,2),(7,1),(7,2),(11,1),(13,1)]:
    q=p**h; first=None; ok=True
    for k in range(0,q-1):
        surv=False
        for b0 in range(q):
            for b1 in range(b0,q):
                b2=q+k-b0-b1
                if b1<=b2<=q-1 and survives((b0,b1,b2),p,h,q,k): surv=True; break
            if surv: break
        if surv and first is None: first=k
        if k<=q-q//p-1 and surv: ok=False
    print(f"q={q}: lemma holds for all k <= q-q/p-1 = {q-q//p-1}: {ok};  least k with a surviving interior monomial: {first}  (q-q/p = {q-q//p})")
