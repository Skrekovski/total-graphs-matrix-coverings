#!/usr/bin/env python3
# G2_q9_bsprof.py -- profiles at a point P of minimal non-trivial blocking sets B (|B|=s, P in B) of PG(2,q):
# the multiset of |l cap B|-1 over the non-tangent lines l through P.   usage: G2_q9_bsprof.py q s
# Enumerates all realisable profiles by SAT (after each solution the found profile is forbidden); "DONE" = list complete.
# Model: x_i (point i in B), |B|=s, P in B, every line meets B, every point of B lies on a tangent (minimality).
# Redundant constraints (standard facts, valid for minimal blocking sets that are not lines): every line has <= s-q points of B;
# every point of B lies on >= 2q+1-s tangents.  Symmetry: the first min(2q+1-s,3) lines through P are tangents
# (PGL(3,q)_P is 3-transitive on the lines through P).
import sys, time, itertools
from pysat.solvers import Glucose4 as Cadical153
from pysat.card import CardEnc, EncType
q=int(sys.argv[1]); s=int(sys.argv[2])
if q==9:
    def A(a,b): return (a%3+b%3)%3+3*((a//3+b//3)%3)
    def M(a,b):
        a0,a1,b0,b1=a%3,a//3,b%3,b//3
        return ((a0*b0-a1*b1)%3)+3*((a0*b1+a1*b0)%3)
elif q==4:
    def A(a,b): return a^b
    def M(a,b): return [[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]][a][b]
else:
    def A(a,b): return (a+b)%q
    def M(a,b): return (a*b)%q
pts=[(1,a,b) for a in range(q) for b in range(q)]+[(0,1,a) for a in range(q)]+[(0,0,1)]
lns=pts
def inc(p,l):
    return A(A(M(p[0],l[0]),M(p[1],l[1])),M(p[2],l[2]))==0
L=[[i for i,p in enumerate(pts) if inc(p,l)] for l in lns]
n=len(pts); P=n-1   # P=(0,0,1)
thruP=[j for j in range(n) if P in L[j]]
top=n
def nv():
    global top; top+=1; return top
cl=[]
x=lambda i:i+1
cl.append([x(P)])
for j in range(n): cl.append([x(i) for i in L[j]])
c=CardEnc.equals(lits=[x(i) for i in range(n)],bound=s,top_id=top,encoding=EncType.seqcounter); top=max(top,c.nv); cl+=c.clauses
# minimality: each point of B has a tangent
tan={}
for j in range(n):
    for i in L[j]:
        t=nv(); tan[(j,i)]=t
        for i2 in L[j]:
            if i2!=i: cl.append([-t,-x(i2)])
for i in range(n):
    cl.append([-x(i)]+[tan[(j,i)] for j in range(n) if i in L[j]])
    # redundant (Blokhuis-Brouwer): every essential point has >= 2q+1-s tangents
    if 2*q+1-s>=2:
        c=CardEnc.atleast(lits=[tan[(j,i)] for j in range(n) if i in L[j]],bound=2*q+1-s,top_id=top,encoding=EncType.seqcounter); top=max(top,c.nv)
        cl+=[c1+[-x(i)] for c1 in c.clauses]
# redundant: every line has <= s-q points of B
for j in range(n):
    c=CardEnc.atmost(lits=[x(i) for i in L[j]],bound=s-q,top_id=top,encoding=EncType.seqcounter); top=max(top,c.nv); cl+=c.clauses
def counter(lits,kmax):
    prev=[True]+[False]*kmax
    for xx in lits:
        cur=[True]
        for j in range(1,kmax+1):
            a=prev[j]; b=prev[j-1]
            if b is False: cur.append(a); continue
            if a is True: cur.append(True); continue
            v=nv()
            if b is True:
                if a is False: cl.append([-v,xx]); cl.append([v,-xx])
                else: cl.append([-v,a,xx]); cl.append([v,-a]); cl.append([v,-xx])
            else:
                if a is False: cl.append([-v,xx]); cl.append([-v,b]); cl.append([v,-xx,-b])
                else: cl.append([-v,a,xx]); cl.append([-v,a,b]); cl.append([v,-a]); cl.append([v,-xx,-b])
            cur.append(v)
        prev=cur
    return prev
tmin=max(1,2*q+1-s); wmax=s-1
Wt=[counter([x(i) for i in L[j] if i!=P],q) for j in thruP]
# symmetry: PGL(3,q)_P acts 3-transitively on lines through P: first min(tmin,3) lines through P are tangents
for k in range(min(tmin,3)):
    for i in L[thruP[k]]:
        if i!=P: cl.append([-x(i)])
N=[None]+[counter([w[j] for w in Wt],q+1) for j in range(1,q+1)]
def parts(tot,maxpart,maxlen):
    if tot==0: yield (); return
    if maxlen==0: return
    for a in range(min(tot,maxpart),0,-1):
        for rest in parts(tot-a,a,maxlen-1): yield (a,)+rest
plist=list(parts(s-1,q,q+1-tmin))
sel={}
for p in plist:
    sv=nv(); sel[p]=sv
    for j in range(1,q+1):
        cnt=sum(1 for w in p if w>=j)
        lo=N[j][cnt] if cnt>=1 else True
        hi=N[j][cnt+1] if cnt+1<=q+1 else False
        if lo is not True: cl.append([-sv,lo] if lo is not False else [-sv])
        if hi is not False: cl.append([-sv,-hi] if hi is not True else [-sv])
cl.append(list(sel.values()))
print(f"q={q} s={s}: {len(plist)} candidate profiles, vars={top}, clauses={len(cl)}",flush=True)
S=Cadical153(bootstrap_with=cl); t0=time.time(); found=[]
while S.solve():
    mod=set(l for l in S.get_model() if l>0)
    B=[i for i in range(n) if x(i) in mod]
    p=tuple(sorted([sum(1 for i in L[j] if i in B)-1 for j in thruP if sum(1 for i in L[j] if i in B)>1],reverse=True))
    # verify
    assert all(any(i in B for i in L[j]) for j in range(n)) and len(B)==s
    found.append(p); print("  profile",p,"B=",[pts[i] for i in B],f"({time.time()-t0:.0f}s)",flush=True)
    S.add_clause([-sel[p]])
print(f"q={q} s={s}: DONE, profiles: {found} ({time.time()-t0:.0f}s)",flush=True)
