# orbsplit2.py -- as orbsplit.py, plus implied "fibre" constraints (Lemma fibre in the note):
# for every second row s of X and every affine line L of the first-row plane,
#   sum_d w_d(s,L) [d in D] >= t*q,  w = q if d_2=-s or l_d(s)=L, 1 if l_d(s) meets L in a point, 0 if parallel.
# Encoded in weakened form:  (some d with weight q is in D)  OR  #{d in D: weight 0} <= k - t*q.
# Also applied to the images of D under row swap and transposition (valid since these preserve coverings).
# usage: orbsplit2.py q t k secs only_case(-1=all)
import sys, itertools, time, threading
from tfold2 import field, setup
from pysat.solvers import Cadical153
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
q,t,k=map(int,sys.argv[1:4]); secs=float(sys.argv[4]); only=int(sys.argv[5])
A,M,els,idx,rk,add,negidx=setup(2,q); N=len(els)
neg={a:b for a in range(q) for b in range(q) if A[a][b]==0}
def mul(X,Y):
    a,b,c,d=X; e,f,g,h=Y
    return (A[M[a][e]][M[b][g]],A[M[a][f]][M[b][h]],A[M[c][e]][M[d][g]],A[M[c][f]][M[d][h]])
GL=[m for m in els if rk[idx[m]]==2]
J1=(1,0,0,0); j=idx[J1]
gens=[]
for P in GL:
    for Q in GL:
        if mul(mul(P,J1),Q)==J1: gens.append([idx[mul(mul(P,X),Q)] for X in els])
gens.append([idx[(a,c,b,d)] for (a,b,c,d) in els])
if q==4: gens.append([idx[tuple(M[v][v] for v in X)] for X in els])
gens.append([idx[tuple(A[x][neg[y]] for x,y in zip(J1,X))] for X in els])
seen=set([0,j]); orbs=[]
for s0 in range(N):
    if s0 in seen: continue
    orb={s0}; st=[s0]
    while st:
        u=st.pop()
        for g in gens:
            v=g[u]
            if v not in orb: orb.add(v); st.append(v)
    seen|=orb; orbs.append(sorted(orb))
pts=list(itertools.product(range(q),repeat=2))
def vadd(u,v): return tuple(A[a][b] for a,b in zip(u,v))
def span(v): return [tuple(M[c][x] for x in v) for c in range(q)]
lines=set()
for p in pts:
    for v in pts:
        if any(v): lines.add(frozenset(vadd(p,w) for w in span(v)))
lines=list(lines); assert len(lines)==q*q+q
pool=IDPool(); x=[pool.id(i) for i in range(N)]
cl=[]
sing=[i for i in range(N) if rk[i]<2]
for X in range(N):
    nX=negidx[X]; cl+=CardEnc.atleast([x[add[nX][s]] for s in sing],bound=t,vpool=pool,encoding=EncType.seqcounter).clauses
cl+=CardEnc.atmost(x,bound=k,vpool=pool,encoding=EncType.seqcounter).clauses
cl+=[[x[0]],[x[j]]]
# symmetries for the fibre constraints: identity, row swap, transpose, both
maps=[lambda m:m, lambda m:(m[2],m[3],m[0],m[1]), lambda m:(m[0],m[2],m[1],m[3]), lambda m:(m[2],m[0],m[3],m[1])]
e=k-t*q; nf=0
if True:
  for mp in maps:
    for s in pts:
        ms=tuple(neg[v] for v in s)
        ld={}
        for d in els:
            d1,d2=(d[0],d[1]),(d[2],d[3])
            if d2==ms: ld[d]=None
            else: ld[d]=frozenset(vadd(tuple(neg[v] for v in d1),w) for w in span(vadd(s,d2)))
        for L in lines:
            heavy=[];zero=[]
            for d in els:
                l=ld[d]; v=x[idx[mp(d)]]   # variable for "mp(d) in D", i.e. d in mp^{-1}(D) (maps are involutions)
                if l is None or l==L: heavy.append(v)
                elif not (l & L): zero.append(v)
            y=pool.id(('y',id(mp),s,L))
            cl.append([-y]+heavy)
            if e<0: cl.append([y])
            elif e==0: cl+=[[y,-z] for z in zero]
            else: cl+=[c+[y] for c in CardEnc.atmost(zero,bound=e,vpool=pool,encoding=EncType.seqcounter).clauses]
            nf+=1
print(f"q={q} t={t} k={k}: orbits {[len(o) for o in orbs]}, fibre constraints {nf}, clauses {len(cl)}",flush=True)
allu=True
for i,o in enumerate(orbs):
    if only>=0 and i!=only: continue
    c2=cl+[[x[o[0]]]]+[[-x[v]] for oo in orbs[:i] for v in oo]
    s_=Cadical153(bootstrap_with=c2); t0=time.time()
    r=s_.solve()
    print(f"  case {i} (orbit size {len(o)}): {'SAT' if r else 'UNSAT'} ({time.time()-t0:.1f}s)",flush=True)
    if r:
        m=set(s_.get_model()); D=[v for v in range(N) if x[v] in m]
        assert all(sum(1 for d in D if rk[add[X][d]]<2)>=t for X in range(N)); print("   D=",[els[v] for v in D]); allu=False; break
print("RESULT", "ALL UNSAT" if allu else "SAT/INCOMPLETE",flush=True)
