"""Small finite fields GF(q), q = p^k <= 64, elements coded 0..q-1 (base-p digits of polynomial)."""
import itertools
CONWAY = {4:(1,1,1), 8:(1,1,0,1), 9:(2,2,1), 16:(1,1,0,0,1), 25:(2,4,1), 27:(1,2,0,1), 32:(1,0,1,0,0,1), 49:(3,6,1)}
def factor_q(q):
    for p in range(2, q+1):
        if q % p == 0:
            k = 0; t = q
            while t % p == 0: t //= p; k += 1
            assert t == 1
            return p, k
class GF:
    def __init__(self, q):
        self.q = q; p, k = factor_q(q); self.p = p; self.k = k
        if k == 1:
            self.add = [[(a+b) % p for b in range(q)] for a in range(q)]
            self.mul = [[(a*b) % p for b in range(q)] for a in range(q)]
        else:
            mod = CONWAY[q]  # low-to-high coefficients, monic of degree k
            def dig(a): return [(a // p**i) % p for i in range(k)]
            def undig(d): return sum(d[i]*p**i for i in range(k))
            self.add = [[undig([(x+y) % p for x, y in zip(dig(a), dig(b))]) for b in range(q)] for a in range(q)]
            def mulf(a, b):
                A = dig(a); B = dig(b); C = [0]*(2*k-1)
                for i in range(k):
                    for j in range(k): C[i+j] = (C[i+j] + A[i]*B[j]) % p
                for i in range(2*k-2, k-1, -1):
                    c = C[i]
                    if c:
                        for j in range(k+1): C[i-k+j] = (C[i-k+j] - c*mod[j]) % p
                return undig(C[:k])
            self.mul = [[mulf(a, b) for b in range(q)] for a in range(q)]
        self.neg = [next(b for b in range(q) if self.add[a][b] == 0) for a in range(q)]
        self.inv = [0] + [next(b for b in range(q) if self.mul[a][b] == 1) for a in range(1, q)]
        self.sub = [[self.add[a][self.neg[b]] for b in range(q)] for a in range(q)]
    def det2(self, a, b, c, d):
        return self.sub[self.mul[a][d]][self.mul[b][c]]
    def polymul(self, f, g):
        h = [0]*(len(f)+len(g)-1)
        A = self.add; M = self.mul
        for i, x in enumerate(f):
            if x:
                for j, y in enumerate(g):
                    if y: h[i+j] = A[h[i+j]][M[x][y]]
        return h
if __name__ == "__main__":
    for q in (2,3,4,5,7,8,9,16,25,27):
        F = GF(q)
        assert all(F.inv[a] for a in range(1,q))
        assert all(F.mul[a][F.add[b][c]] == F.add[F.mul[a][b]][F.mul[a][c]] for a in range(q) for b in range(q) for c in range(q))
        assert all(F.mul[a][F.mul[b][c]] == F.mul[F.mul[a][b]][c] for a in range(q) for b in range(q) for c in range(q))
    print("ok")
