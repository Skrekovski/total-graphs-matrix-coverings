"""Independent checker: determinant by permutations, actions by full products.
Usage: python3 verify_certificate.py certificate_M4F2.json
No nonstandard libraries. The certificate is not trusted.
"""
import itertools
import json
import sys

cert = json.load(open(sys.argv[1]))
n = cert['n']
assert n == 4
N = 1 << (n*n)
perms = list(itertools.permutations(range(n)))
masks = [sum(1 << (n*i+p[i]) for i in range(n)) for p in perms]
# In characteristic two the signs of permutation terms all equal +1.
det = [sum((x & m) == m for m in masks) % 2 for x in range(N)]
assert sum(det) == 20160

def rank(x):
    # Column space computed as an explicit set, independently of elimination.
    span = {0}
    for j in range(n):
        col = sum(((x >> (n*i+j)) & 1) << i for i in range(n))
        span |= {v ^ col for v in span}
    return len(span).bit_length()-1

ranks = [rank(x) for x in range(N)]
assert all(bool(det[x]) == (ranks[x] == n) for x in range(N))

def mul(a, b):
    z = 0
    for i in range(n):
        row = 0
        for j in range(n):
            if (a >> (n*i+j)) & 1:
                row ^= (b >> (n*j)) & ((1 << n)-1)
        z |= row << (n*i)
    return z

I = sum(1 << (n*i+i) for i in range(n))
for r in range(1, n+1):
    B = sum(1 << (n*i+i) for i in range(r))
    gens = []
    for i in range(r):
        for j in range(r):
            if i != j:
                T = I ^ (1 << (n*i+j))
                gens.append((T, T))
    for i in range(r, n):
        for j in range(r, n):
            if i != j:
                T = I ^ (1 << (n*i+j))
                gens.extend([(T, I), (I, T)])
    for i in range(r):
        for j in range(r, n):
            gens.append((I ^ (1 << (n*i+j)), I))
            gens.append((I, I ^ (1 << (n*j+i))))
    # Transvections generate GL(k,2); swaps are not necessary here.
    assert all(det[P] and det[Q] and mul(mul(P, B), Q) == B for P,Q in gens)
    # A linear map on bit matrices is reconstructed from its action on basis units.
    tables = []
    for P,Q in gens:
        images = [mul(mul(P, 1 << k), Q) for k in range(n*n)]
        table = [0] * N
        for x in range(1, N):
            low = x & -x
            table[x] = table[x ^ low] ^ images[low.bit_length()-1]
        tables.append(table)
    allowed = {x for x in range(N) if ranks[x] <= r and ranks[x ^ B] <= r}
    covered_orbits = set()
    records = [a for a in cert['records'] if a['r'] == r]
    for rec in records:
        C = rec['C']
        assert C in allowed and C not in covered_orbits
        orbit = {C}
        queue = [C]
        for x in queue:
            for table in tables:
                y = table[x]
                assert y in allowed
                if y not in orbit:
                    orbit.add(y)
                    queue.append(y)
        assert len(orbit) == rec['orbit_size']
        covered_orbits |= orbit
        candidates = {d for d in allowed if ranks[d ^ C] <= r}
        for x in rec['witnesses']:
            assert 0 <= x < N and det[x] and det[x ^ B] and det[x ^ C]
            candidates = {d for d in candidates if not det[x ^ d]}
        assert not candidates, (r, C, candidates)
    assert covered_orbits == allowed
    print('verified r=%d: %d orbits, %d possible third centres' % (r, len(records), len(allowed)), flush=True)

canonical = [0] + [1 << j for j in range(n)]
assert all(any(not det[x ^ d] for d in canonical) for x in range(N))
print('VERIFIED: kappa(M_4(F_2)) = gamma = gamma_t = 5; no cover with <=4 centres.')
