"""Positive controls, direct expansion, and independent determinant rejection."""
import itertools
import random
from pathlib import Path
from linear_lift import Field, equations, check

F=Field(9);rng=random.Random(27112026)
A,M,S,N=F.add,F.mul,F.sub,F.neg
here=Path(__file__).resolve().parent

def det(d):return S[M[d[0]][d[3]]][M[d[1]][d[2]]]
def prod(a,b):
    return [A[M[a[0]][b[0]]][M[a[1]][b[2]]],A[M[a[0]][b[1]]][M[a[1]][b[3]]],
            A[M[a[2]][b[0]]][M[a[3]][b[2]]],A[M[a[2]][b[1]]][M[a[3]][b[3]]]]
def gl():
    while True:
        d=[rng.randrange(9) for _ in range(4)]
        if det(d):return d
def uncovered(D):
    # Deliberately no line bitsets: compute determinants directly.
    P={(d[0],d[2]) for d in D}
    for x,y in itertools.product(range(9),repeat=2):
        if (x,y) in P:continue
        for u,v in itertools.product(range(9),repeat=2):
            if all(S[M[S[x][d[0]]][S[v][d[3]]]][M[S[u][d[1]]][S[y][d[2]]]] for d in D):
                return (x,u,y,v)
    return None

for a,b,c in itertools.product(range(9),repeat=3):
    assert M[a][A[b][c]]==A[M[a][b]][M[a][c]]
    assert M[a][M[b][c]]==M[M[a][b]][c]
assert M[3][3]==2
print('F9 field axioms passed',flush=True)

D0=[[x,0,0,0] for x in range(9)]+[[0,x,0,0] for x in range(1,9)]
controls=[]
for trial in range(24):
    L,R,T=gl(),gl(),[rng.randrange(9) for _ in range(4)]
    D=[[A[x][y] for x,y in zip(prod(prod(L,d),R),T)] for d in D0]
    assert uncovered(D) is None
    P=[(d[0],d[2]) for d in D];B=[c for d in D for c in (d[1],d[3])]
    assert check(equations(P,F),B,F)
    controls.append((P,B))
print('24 actual 17-coverings: linear equations and direct determinant checks passed',flush=True)
with (here/'controls.dat').open('w') as f:
    f.write(str(len(controls))+'\n')
    for i,(P,B) in enumerate(controls):
        f.write(f'positive{i} 17 1\n')
        f.write(' '.join(str(c) for p in P for c in p)+'\n')
        f.write(' '.join(map(str,B))+'\n')

# Directly expand the complete bivariate fibre polynomial, with constants.
for trial in range(20):
    D=[[rng.randrange(9) for _ in range(4)] for _ in range(16)]
    P=[(d[0],d[2]) for d in D];B=[c for d in D for c in (d[1],d[3])]
    rows=equations(P,F)
    x,y=rng.randrange(9),rng.randrange(9)
    poly={(0,0):1}
    for d in D:
        w0,w1=S[d[0]][x],S[d[2]][y]
        terms=[((0,1),w0),((1,0),N[w1]),((0,0),S[M[w0][d[3]]][M[w1][d[1]]])]
        nxt={}
        for (a,b),v in poly.items():
            for (c,e),w in terms:
                key=(a+c,b+e);nxt[key]=A[nxt.get(key,0)][M[v][w]]
        poly=nxt
    for k in (7,8):
        row=rows[(9*x+y)*2+(k-7)]
        val=0
        for a,b in zip(row,B):val=A[val][M[a][b]]
        assert val==poly.get((k,15-k),0)
print('20 independent full-polynomial coefficient comparisons passed',flush=True)

words=iter((here/'cases.dat').read_text().split());nc=int(next(words))
for z in range(nc):
    name=next(words);m=int(next(words));dim=int(next(words))
    P=[(int(next(words)),int(next(words))) for _ in range(m)]
    basis=[[int(next(words)) for _ in range(2*m)] for _ in range(dim)]
    if name!='case71_class2.txt':continue
    candidates=[[0]*(2*m)]
    for pivot in range(dim):
        for tail in itertools.product(range(9),repeat=dim-pivot-1):
            v=basis[pivot][:]
            for c,b in zip(tail,basis[pivot+1:]):
                v=[A[x][M[c][y]] for x,y in zip(v,b)]
            candidates.append(v)
    for B in candidates:
        D=[[p[0],B[2*i],p[1],B[2*i+1]] for i,p in enumerate(P)]
        assert uncovered(D) is not None
    print(f'Independent Python determinant enumeration: {name}, {len(candidates)} candidates, all rejected',flush=True)
print('ALL VALIDATION TESTS PASSED',flush=True)
