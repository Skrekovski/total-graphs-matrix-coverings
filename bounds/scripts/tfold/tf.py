# tf.py -- driver for t-fold coverings (uses the model in tfold2.py)
# usage: tf.py row n q t | tf.py check n q t k r [seconds]
import sys, time, threading
from tfold2 import field, setup, rank, sumf
import itertools
from pysat.solvers import Cadical153
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
def run(cl, secs):
    s=Cadical153(bootstrap_with=cl)
    tm=threading.Timer(secs, s.interrupt); tm.start()
    r=s.solve_limited(expect_interrupt=True); tm.cancel()
    return r, (s.get_model() if r else None)
def rowopt(n,q,t,secs=900,lo=None):
    A,M=field(q); pts=list(itertools.product(range(q),repeat=n))
    hyps=set()
    for u in itertools.product(range(q),repeat=n):
        if not any(u): continue
        for c in range(q):
            hyps.add(frozenset(i for i,x in enumerate(pts) if sumf([M[a][b] for a,b in zip(u,x)],A)==c))
    lo=t if lo is None else lo
    for k in range(lo,len(pts)+1):
        pool=IDPool(); x=[pool.id(i) for i in range(len(pts))]; cl=[[x[0]]]  # translation: 0 in B
        for H in hyps:
            cl+=CardEnc.atleast([x[i] for i in H],bound=t,vpool=pool,encoding=EncType.seqcounter).clauses
        cl+=CardEnc.atmost(x,bound=k,vpool=pool,encoding=EncType.seqcounter).clauses
        r,m=run(cl,secs)
        if r is None: return f">={k} (timeout)"
        if r:
            B=[pts[i] for i in range(len(pts)) if m[x[i]-1]>0]
            assert all(len([1 for b in B if pts.index(b) in H])>=t for H in hyps)
            return k
def check(n,q,t,k,r,secs):
    S=setup(n,q); A,M,els,idx,rk,add,negidx=S; N=len(els)
    sing=[i for i in range(N) if rk[i]<n]
    Jr=tuple(1 if (i//n==i%n and i//n<r) else 0 for i in range(n*n)); j=idx[Jr]
    pool=IDPool(); x=[pool.id(i) for i in range(N)]; cl=[[x[0]],[x[j]]]
    if r>1:
        low=[i for i in range(1,N) if rk[i]<r]
        for a in range(N):
            for l in low:
                b=add[a][l]
                if a<b: cl.append([-x[a],-x[b]])
    for X in range(N):
        nX=negidx[X]; cov=[x[add[nX][s]] for s in sing]
        cl+=CardEnc.atleast(cov,bound=t,vpool=pool,encoding=EncType.seqcounter).clauses
    cl+=CardEnc.atmost(x,bound=k,vpool=pool,encoding=EncType.seqcounter).clauses
    t0=time.time(); res,m=run(cl,secs)
    out={None:'TIMEOUT',True:'SAT',False:'UNSAT'}[res]
    D=None
    if res:
        D=[i for i in range(N) if m[x[i]-1]>0]
        for X in range(N): assert sum(1 for d in D if rk[add[X][d]]<n)>=t
        D=[els[i] for i in D]
    print(f"CHECK n={n} q={q} t={t} k={k} r={r}: {out} ({time.time()-t0:.1f}s) {D if D else ''}",flush=True)
if __name__=='__main__':
    m=sys.argv[1]; a=list(map(int,sys.argv[2:]))
    if m=='row': print(f"TAU n={a[0]} q={a[1]} t={a[2]}: {rowopt(*a[:3])}",flush=True)
    elif m=='rowk': print(f"TAU n={a[0]} q={a[1]} t={a[2]}: smallest feasible size >= {a[3]} is {rowopt(a[0],a[1],a[2],900,a[3])}",flush=True)
    else: check(*a[:5], a[5] if len(a)>5 else 900)
