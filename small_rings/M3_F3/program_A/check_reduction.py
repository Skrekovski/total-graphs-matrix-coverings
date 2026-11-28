# Sanity check of the Schur-complement reduction (monotonicity in n) and of the merging of rank-one stars, on random sets D in M_n(F_q).
import itertools, random
import numpy as np
random.seed(1)
def det_mod(M,q):
    M=[list(map(int,r)) for r in M]; n=len(M); d=1
    for c in range(n):
        p=next((i for i in range(c,n) if M[i][c]%q),None)
        if p is None: return 0
        if p!=c: M[c],M[p]=M[p],M[c]; d=-d
        d=d*M[c][c]%q; iv=pow(M[c][c],q-2,q)
        for i in range(c+1,n):
            f=M[i][c]*iv%q
            M[i]=[(a-f*b)%q for a,b in zip(M[i],M[c])]
    return d%q
def rnd(n,q): return np.array([[random.randrange(q) for _ in range(n)] for _ in range(n)])
def rndgl(n,q):
    while True:
        g=rnd(n,q)
        if det_mod(g,q): return g
tests=0
for (n,q) in [(3,3),(3,2),(4,3),(3,5),(2,5)]:
  for trial in range(60):
    m=random.randrange(2,n*(q-1)+1)
    D=[rnd(n,q) for _ in range(m)]
    star=random.random()<0.5
    if star:  # make D[0..k-1] a star c + f_i a^T
        k=random.randrange(2,m+1); a=np.array([random.randrange(q) for _ in range(n)])
        while not a.any(): a=np.array([random.randrange(q) for _ in range(n)])
        for i in range(1,k):
            f=np.array([random.randrange(q) for _ in range(n)]); D[i]=(D[0]+np.outer(f,a))%q
        while True:
            v0=np.array([random.randrange(q) for _ in range(n)])
            if a.dot(v0)%q: break
    else:
        v0=np.array([random.randrange(q) for _ in range(n)])
        while not v0.any(): v0=np.array([random.randrange(q) for _ in range(n)])
    P=[tuple((d@v0)%q) for d in D]
    # find missed affine hyperplane phi.w = mu  (exists by Jamison since m<=n(q-1))
    hyp=None
    for phi in itertools.product(range(q),repeat=n):
        if not any(phi): continue
        vals={sum(a_*b_ for a_,b_ in zip(phi,p))%q for p in P}
        miss=[x for x in range(q) if x not in vals]
        if miss: hyp=(np.array(phi),miss[0]); break
    assert hyp is not None, "Jamison violated?!"
    phi,mu=hyp
    # bases: right basis R with last column v0 ; left basis L with last row phi
    while True:
        R=rndgl(n,q); R[:,n-1]=v0
        if det_mod(R,q): break
    while True:
        L=rndgl(n,q); L[n-1,:]=phi
        if det_mod(L,q): break
    if star:
        # translate by X1 = -(D[0]) - mu' w a^T so that star members become rank one with nonzero corner
        # use general recipe: D2 = L (D - D[0] + X1) R with X1 = kappa * w a^T, phi(w)=1, kappa chosen s.t. corners nonzero
        w=None
        for cand in itertools.product(range(q),repeat=n):
            if sum(a_*b_ for a_,b_ in zip(phi,cand))%q==1: w=np.array(cand); break
        av=int(a.dot(v0))%q
        vals={int(phi@((d-D[0])@v0))%q for d in D}
        missed=[x for x in range(q) if x not in vals]
        x=missed[0]            # x != 0 since 0 in vals
        kappa=(-x*pow(av,q-2,q))%q
        X1=(kappa*np.outer(w,a)-D[0])%q
        D2=[(L@((d+X1)%q)@R)%q for d in D]
    else:
        X1=np.zeros((n,n),dtype=int)
        Enn=np.zeros((n,n),dtype=int); Enn[n-1,n-1]=1
        D2=[((L@d@R)-mu*Enn)%q for d in D]
    red=[]
    for d in D2:
        dl=int(d[n-1,n-1]); assert dl%q!=0
        S=(d[:n-1,:n-1]-pow(dl,q-2,q)*np.outer(d[:n-1,n-1],d[n-1,:n-1]))%q
        red.append(S)
    if star:
        assert all((red[i]==red[0]).all() for i in range(k)), "star did not merge"
    # check: for random X', (exists d' with det(X'+d')=0) <=> (exists d2 with det(diag(X',0)+d2)=0)
    for _ in range(40):
        Xp=rnd(n-1,q); X=np.zeros((n,n),dtype=int); X[:n-1,:n-1]=Xp
        a1=any(det_mod((Xp+S)%q,q)==0 for S in red)
        a2=any(det_mod((X+d)%q,q)==0 for d in D2)
        assert a1==a2
        # and D2 covering-equivalent to D: X covered by D2 iff L^{-1}(X)R^{-1} - shift covered by D (skip; standard)
    tests+=1
print("all",tests,"random tests passed")
