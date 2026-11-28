# Per-fibre test of the next-to-leading lemma on hand-built fibre coverings by 16 lines
# (7 parallel + 9 transversals matching two missing parallel lines), X+d convention.
import itertools, random, sys
sys.argv=[sys.argv[0]]
from indep_check import ADD, MUL, NEG, INV, sub, equations, dot, q
rng=random.Random(5)
def fibre_cov_plus(D,x):  # det(X+d)=0, X=[-x|u]
    for u in itertools.product(range(q),repeat=2):
        if not any(sub(MUL[sub(a[0],x[0])][ADD[u[1]][b[1]]],MUL[ADD[u[0]][b[0]]][sub(a[1],x[1])])==0 for a,b in D): return False
    return True
ok=0; bad=0
for trial in range(40):
    x=(rng.randrange(9),rng.randrange(9))
    d0=(1,rng.randrange(9))       # direction of the parallel class, as a vector
    # points p on lines p = s*n + t*d0 with n transversal; parallel lines indexed by s
    n=(0,1) if d0[0] else (1,0)
    pt=lambda s,t:(ADD[MUL[s][n[0]]][MUL[t][d0[0]]],ADD[MUL[s][n[1]]][MUL[t][d0[1]]])
    S=rng.sample(range(9),9); used=S[:7]; m1,m2=S[7],S[8]
    D=[]
    for s in used:
        lam=rng.randrange(1,9); a=(ADD[x[0]][MUL[lam][d0[0]]],ADD[x[1]][MUL[lam][d0[1]]])
        p=pt(s,rng.randrange(9)); D.append((a,(NEG[p[0]],NEG[p[1]])))
    perm=list(range(9)); rng.shuffle(perm)
    for t in range(9):
        p1=pt(m1,t); p2=pt(m2,perm[t]); w=(sub(p2[0],p1[0]),sub(p2[1],p1[1]))
        lam=rng.randrange(1,9); a=(ADD[x[0]][MUL[lam][w[0]]],ADD[x[1]][MUL[lam][w[1]]])
        D.append((a,(NEG[p1[0]],NEG[p1[1]])))
    assert fibre_cov_plus(D,x)
    P=[a for a,b in D]; B=[c for a,b in D for c in b]
    xs=[y for y in itertools.product(range(9),repeat=2) if y not in P]
    rows=equations(P); n_=xs.index(x)
    if dot(rows[2*n_],B)==0 and dot(rows[2*n_+1],B)==0: ok+=1
    else: bad+=1
    # negative control: perturb one b -> fibre usually uncovered and equation usually fails
print('covered fibres tested',ok+bad,'equations satisfied',ok,'violated',bad)
# negative control: random D, random x
viol=0;cov=0
for trial in range(40):
    D=[((rng.randrange(9),rng.randrange(9)),(rng.randrange(9),rng.randrange(9))) for _ in range(16)]
    P=[a for a,b in D]; B=[c for a,b in D for c in b]
    xs=[y for y in itertools.product(range(9),repeat=2) if y not in P]; x=xs[0]
    rows=equations(P)
    if dot(rows[0],B) or dot(rows[1],B): viol+=1
    cov+=fibre_cov_plus(D,x)
print('random D: equations violated in',viol,'of 40; fibres covered',cov)
