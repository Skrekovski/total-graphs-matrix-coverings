# tfold2.py -- t-fold singular-sum coverings of M_n(F_q) vs t-fold affine hyperplane blocking sets.
# usage: tfold2.py row n q t            -> min t-fold hyperplane blocking set of AG(n,q) (exact, SAT)
#        tfold2.py check n q t k        -> is there a t-fold covering of M_n(F_q) with k elements? (symmetry-broken SAT)
#        tfold2.py min n q t [kstart]   -> exact kappa_t by increasing k (symmetry-broken)
import itertools, sys, time
from pysat.solvers import Cadical153
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
def field(q):
    if q in (2,3,5,7):
        A=[[(a+b)%q for b in range(q)] for a in range(q)]; M=[[(a*b)%q for b in range(q)] for a in range(q)]
    elif q==4:
        M=[[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]]; A=[[a^b for b in range(q)] for a in range(q)]
    else: raise ValueError
    return A,M
def rank(rows,q,A,M):
    # Gaussian elimination over F_q
    inv={a:b for a in range(1,q) for b in range(1,q) if M[a][b]==1}
    neg={a:b for a in range(q) for b in range(q) if A[a][b]==0}
    R=[list(r) for r in rows]; r=0; ncol=len(R[0])
    for c in range(ncol):
        piv=next((i for i in range(r,len(R)) if R[i][c]),None)
        if piv is None: continue
        R[r],R[piv]=R[piv],R[r]; iv=inv[R[r][c]]; R[r]=[M[iv][v] for v in R[r]]
        for i in range(len(R)):
            if i!=r and R[i][c]:
                f=neg[R[i][c]]; R[i]=[A[R[i][j]][M[f][R[r][j]]] for j in range(ncol)]
        r+=1
    return r
def setup(n,q):
    A,M=field(q)
    els=list(itertools.product(range(q),repeat=n*n)); idx={e:i for i,e in enumerate(els)}
    rk=[rank([e[i*n:(i+1)*n] for i in range(n)],q,A,M) for e in els]
    N=len(els)
    add=[[idx[tuple(A[a][b] for a,b in zip(els[i],els[j]))] for j in range(N)] for i in range(N)]
    neg={a:b for a in range(q) for b in range(q) if A[a][b]==0}
    negidx=[idx[tuple(neg[v] for v in e)] for e in els]
    return A,M,els,idx,rk,add,negidx
def rowopt(n,q,t):
    A,M=field(q)
    pts=list(itertools.product(range(q),repeat=n))
    # affine hyperplanes: {x: <u,x> = c}, u nonzero up to scalar
    hyps=set()
    for u in itertools.product(range(q),repeat=n):
        if not any(u): continue
        for c in range(q):
            H=frozenset(i for i,x in enumerate(pts) if (lambda s: s)(sumf([M[a][b] for a,b in zip(u,x)],A))==c)
            hyps.add(H)
    for k in range(t,len(pts)+1):
        pool=IDPool(); x=[pool.id(i) for i in range(len(pts))]; cl=[]
        ok=True
        for H in hyps:
            if len(H)<t: return None
            cl+=CardEnc.atleast([x[i] for i in H],bound=t,vpool=pool,encoding=EncType.seqcounter).clauses
        cl+=CardEnc.atmost(x,bound=k,vpool=pool,encoding=EncType.seqcounter).clauses
        if Cadical153(bootstrap_with=cl).solve(): return k
def sumf(l,A):
    s=0
    for v in l: s=A[s][v]
    return s
def check(n,q,t,k,S=None,verbose=True):
    if S is None: S=setup(n,q)
    A,M,els,idx,rk,add,negidx=S; N=len(els)
    sing=[i for i in range(N) if rk[i]<n]
    res={}
    import os
    RS=[int(v) for v in os.environ["RONLY"].split(",")] if os.environ.get("RONLY") else range(1,n+1)
    for r in RS:
        # WLOG 0 in D and J_r in D, and every difference of two members of D has rank >= r
        Jr=tuple(1 if (i//n==i%n and i//n<r) else 0 for i in range(n*n)); j=idx[Jr]
        pool=IDPool(); x=[pool.id(i) for i in range(N)]; cl=[[x[0]],[x[j]]]
        if r>1:
            low=[i for i in range(1,N) if rk[i]<r]
            for a in range(N):
                for l in low:
                    b=add[a][l]
                    if a<b: cl.append([-x[a],-x[b]])
        # coverage: X+d singular <=> d in -X + Sing
        for X in range(N):
            nX=negidx[X]; cov=[x[add[nX][s]] for s in sing]
            cl+=CardEnc.atleast(cov,bound=t,vpool=pool,encoding=EncType.seqcounter).clauses
        cl+=CardEnc.atmost(x,bound=k,vpool=pool,encoding=EncType.seqcounter).clauses
        t0=time.time(); s=Cadical153(bootstrap_with=cl); sat=s.solve()
        D=[i for i in range(N) if x[i] in set(s.get_model())] if sat else None
        if verbose: print(f"  n={n} q={q} t={t} k={k} r={r}: {'SAT' if sat else 'UNSAT'} ({time.time()-t0:.1f}s)",flush=True)
        if sat:
            # verify
            for X in range(N):
                assert sum(1 for d in D if rk[add[X][d]]<n)>=t
            return [els[i] for i in D]
    return None
if __name__=='__main__':
    mode=sys.argv[1]; n,q,t=map(int,sys.argv[2:5])
    if mode=='row': print(f"ROW n={n} q={q} t={t}: {rowopt(n,q,t)}",flush=True)
    elif mode=='check':
        k=int(sys.argv[5]); D=check(n,q,t,k); print(f"CHECK n={n} q={q} t={t} k={k}: {'SAT '+str(D) if D else 'UNSAT'}",flush=True)
    elif mode=='min':
        S=setup(n,q); k=int(sys.argv[5]) if len(sys.argv)>5 else t
        while True:
            D=check(n,q,t,k,S)
            if D: print(f"KAPPA n={n} q={q} t={t}: {k}  D={D}",flush=True); break
            k+=1
