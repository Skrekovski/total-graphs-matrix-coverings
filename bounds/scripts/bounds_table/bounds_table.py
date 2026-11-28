#!/usr/bin/env python3
"""Numerical companion to notes/lower_bounds_M2.tex (exact integer / rational arithmetic).

For prime powers q it evaluates the lower bounds for kappa(M_2(F_q)):
  BS   : b(q)+1 with Bruen's bound b(q) >= q+ceil(sqrt q)+1 (q >= 7), and b(p) >= 3(p+1)/2
         (Blokhuis) for primes p >= 7; for q <= 5 the exact value 2q-1;
  P3D  : the three-dimensional pair count, least m with m(m-1) >= 2q(3q-3-m);
  C0   : the cubic bound m_0(q) (least m <= 2q-2 with Delta >= 0 and Psi(q,m) >= 0, else 2q-1);
  DS2  : 2q - q/p  (the prime-field bound of the companion paper [DS2]);
and records which bound is the best.  It also verifies the arithmetic claims in the note:
  - the polynomial identity at the end of the proof of the b(q)+1 theorem;
  - the table values in the note;
  - m_0(q) - c_0 q >= -0.53 for all prime powers 25 <= q < 3000;
  - the leading term 2(x+2) G(x) = 4(8x^3+29x^2-49x-36) of Psi(q, xq)/q^4.
Usage:  python3 bounds_table.py            (runtime about one second)
"""
from fractions import Fraction as Fr
from math import comb, isqrt, sqrt

ok = True
def check(cond, msg):
    global ok
    print(("  ok   " if cond else "  FAIL ") + msg)
    ok = ok and cond

def ppower(n):
    for p in range(2, n + 1):
        if n % p == 0:
            h = 0
            while n % p == 0:
                n //= p; h += 1
            return (p, h) if n == 1 else None
    return None
def isprime(n): return n > 1 and all(n % d for d in range(2, isqrt(n) + 1))
def ceil_sqrt(q):
    s = isqrt(q); return s if s * s == q else s + 1

def bound_BS(q):
    if q <= 5: return 2 * q - 1
    b = q + ceil_sqrt(q) + 1
    if isprime(q): b = max(b, 3 * (q + 1) // 2)
    return b + 1
def least(q, test):
    for m in range(q, 2 * q - 1):
        if test(q, m): return m
    return 2 * q - 1
def P3D(q, m): return m * (m - 1) >= 2 * q * (3 * q - 3 - m)
def Delta(q, m): return Fr(m * (m - 1), 2) - (q + 1) * (3 * q - 3 - m)
def Psi(q, m):
    w = m + 1
    K = (q + 1) * w * (w - 1) * (w - 2) - 5 * w * (w - 1) * (q + 1) ** 2 + 12 * w * q * (q + 1) ** 2 \
        - 12 * ((q * q + 1) * (q * q + q + 1) - w)
    c1 = 10 * (q * q + 3 * q + m + 2) - 2 * (q + 1) * (m - 1)
    c2 = 10 * (m + 1) * (q + 1) - 6 * (q * q + q + 1)
    D = Delta(q, m)
    eps = 2 * D / (m + 2 * q + 1)
    return K + c1 * (D + (q + 1) * eps) + 2 * c2 * (q + 1) * eps
def C0(q, m): return Delta(q, m) >= 0 and Psi(q, m) >= 0
def DS2(q):
    p, h = ppower(q); return 2 * q - q // p

# ------------------------------------------------------------------ c_0
lo, hi = 1.6, 2.0
for _ in range(200):
    mid = (lo + hi) / 2
    if 8 * mid ** 3 + 29 * mid ** 2 - 49 * mid - 36 < 0: lo = mid
    else: hi = mid
c0 = lo
print("c_0 = %.6f (root of 8x^3+29x^2-49x-36),  sqrt7-1 = %.6f" % (c0, sqrt(7) - 1))

# ------------------------------------------------------------------ b(q)+1 theorem: final polynomial identity
print("[1] arithmetic in the proof of kappa >= b(q)+1")
def Fq(q, v):
    v = Fr(v)
    return v * (v - 1) * (v - 2) * (q + 1) - 5 * v * (v - 1) * (q + 1) ** 2 + 12 * v * q * (q + 1) ** 2 \
        - 12 * ((q * q + 1) * (q * q + q + 1) - v)
good = True
for q in range(7, 400):
    V = Fr(3 * q + 5, 2); x = q - 7
    if 8 * (Fq(q, V) + 38 * (q + 1)) != -352 - 4736 * x - 2028 * x ** 2 - 300 * x ** 3 - 15 * x ** 4: good = False
    # F_q'(V) and F_q''(v) <= F_q''(V) = -(q+1)^2 on [0,V]
    if -q * q + 13 * q - 4 > 38: good = False
check(good, "8(F_q(V)+38(q+1)) = -352-4736x-2028x^2-300x^3-15x^4 (x=q-7), and -q^2+13q-4 <= 38, for 7 <= q < 400")
# derivatives of the cubic F_q(v) in v (exact): F(v) = A v^3 + B v^2 + C v + D
good = True
for q in range(7, 400):
    pts = [Fq(q, v) for v in range(4)]
    # finite differences give the cubic's coefficients
    d1 = [pts[i + 1] - pts[i] for i in range(3)]; d2 = [d1[i + 1] - d1[i] for i in range(2)]; d3 = d2[1] - d2[0]
    A = d3 / 6
    def F2(v): return 6 * A * v + (d2[0] - 6 * A)  # second derivative: F''(v) = 6Av + 2B, with 2B = d2[0]-6A
    V = Fr(3 * q + 5, 2)
    if F2(V) != -(q + 1) ** 2 or A <= 0: good = False
    # F'(V) = (5q+9)(3q^2-10q-1)/4
    B2 = (d2[0] - 6 * A) / 2; C = d1[0] - A - B2
    if 3 * A * V * V + 2 * B2 * V + C != Fr((5 * q + 9) * (3 * q * q - 10 * q - 1), 4): good = False
check(good, "F_q''(V) = -(q+1)^2, F_q increasing convexity sign, F_q'(V) = (5q+9)(3q^2-10q-1)/4, 7 <= q < 400")

# ------------------------------------------------------------------ table values in the note
print("[2] values quoted in the note")
qs = [16, 25, 27, 32, 49, 64, 81, 101, 199]
check([least(q, P3D) for q in qs] == [26, 41, 44, 52, 80, 105, 133, 166, 327],
      "pair count: 26,41,44,52,80,105,133,166,327 for q=16,25,27,32,49,64,81,101,199")
qs2 = qs + [256, 1024]
check([least(q, C0) for q in qs2] == [27, 42, 45, 53, 82, 107, 135, 168, 332, 427, 1707],
      "cubic bound: 27,42,45,53,82,107,135,168,332,427,1707 for q=16,...,199,256,1024")
# P3D >= BS for q >= 16, equality only q = 17, 19
pp = [q for q in range(16, 3000) if ppower(q)]
check(all(least(q, P3D) >= bound_BS(q) for q in pp), "pair count >= b(q)+1 (Bruen/Blokhuis form) for all prime powers 16 <= q < 3000")
print("       equality cases:", [q for q in pp if least(q, P3D) == bound_BS(q)])
mn = min(least(q, C0) - c0 * q for q in range(25, 3000) if ppower(q))
print("       min over prime powers 25 <= q < 3000 of m_0(q) - c_0 q = %.4f" % mn)
check(mn >= -0.53, "m_0(q) >= c_0 q - 0.53 for all prime powers 25 <= q < 3000")
nonmono = [q for q in range(3, 600) if ppower(q) and any(not C0(q, m) for m in range(least(q, C0), 2 * q - 1))]
print("       prime powers q < 600 where the criterion C0 is not monotone in m above m_0:", nonmono)

# ------------------------------------------------------------------ asymptotics of Psi
print("[3] leading term of Psi(q, xq)")
def G(x): return Fr(4) * (8 * x ** 3 + 29 * x ** 2 - 49 * x - 36) / (2 * (x + 2))
good = True
for x in (Fr(8, 5), Fr(5, 3), Fr(17, 10), Fr(2)):
    vals = []
    for q in (10 ** 4, 10 ** 5, 10 ** 6):
        m = int(x * q)
        vals.append(abs(Psi(q, m) / Fr(q) ** 4 - G(Fr(m, q))) * q)
    if not all(v < 1000 for v in vals): good = False
check(good, "|Psi(q,m)/q^4 - G(m/q)| = O(1/q) on samples (x = 1.6, 5/3, 1.7, 2)")

# ------------------------------------------------------------------ main table
print("[4] comparison of the bounds (best bound listed; b(q)+1 uses the lower bounds of Bruen and Blokhuis for b(q))")
print("     q    p  h |  b(q)+1  pair3D  cubic  2q-q/p | best      2q-1")
rows = [q for q in range(3, 1025) if ppower(q)]
best_count = {}
for q in rows:
    p, h = ppower(q)
    vals = {"b(q)+1": bound_BS(q), "pair3D": least(q, P3D), "cubic": least(q, C0), "2q-q/p": DS2(q)}
    b = max(vals.values()); names = [k for k, v in vals.items() if v == b]
    key = (("prime" if h == 1 else "p=%d,h>=2" % p if p <= 3 else "p>=5,h>=2"), "/".join(names))
    best_count[key] = best_count.get(key, 0) + 1
    if q <= 64 or q in (81, 101, 121, 125, 128, 169, 199, 243, 256, 343, 512, 625, 729, 1024):
        print("  %4d %4d %2d | %7d %7d %6d %7d | %-14s %5d" % (q, p, h, vals["b(q)+1"], vals["pair3D"], vals["cubic"],
                                                         vals["2q-q/p"], "/".join(names), 2 * q - 1))
print("  summary over prime powers q <= 1024 (class, best bound(s)): count")
for k in sorted(best_count): print("    ", k, best_count[k])

print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
