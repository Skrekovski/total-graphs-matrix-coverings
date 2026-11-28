#!/usr/bin/env python3
# G2_q9_planar_sat.py -- planar profile model PM(q,m) for a hypothetical covering of M_2(F_q) with m <= 2q-2 lines.
#
# Unknown: a weight function mu : AG(2,q) -> {0,..,mumax}, sum mu = m   (mu(Y) = number of lines of the covering through the
# point Y of the affine plane rho \ L, rho a plane through L).  Constraints (all proved in note/q9_kappa17.pdf, Secs. 3-5):
#  (A) every affine line has weight <= m-q                                   [note, Theorem 3.2 (G)]
#  (B) every parallel class contains >= 2q-1-m lines of weight 0             [Corollary L]
#  (M) mu(Y) <= mumax := m - smin + 2, smin = least size of a nontrivial minimal blocking set of PG(2,q)
#  (P) for every point Z with mu(Z)=0 that lies on a line of weight 0, the multiset of weights of the q+1 lines through Z
#      is  profile(B',P) + (m+1-|B'|) extra units,  for a minimal nontrivial blocking set B' of PG(2,q), |B'| <= m+1, and P in B'
#      (the profiles are read from the file produced by G2_q9_bsprof.py)
#  (T) [option T] trace lines: every point Y with mu(Y)>=2 has a line g through Y such that for every Z as in (P) on g the
#      set B' in (P) has |B'| <= m; and in general #(trace lines through Z) <= m+1-|B'|
#  (S) [option S, q=9 only] if B' is a Baer subplane, the q+1 lines through Z contain a Baer subpencil of 4 lines of weight >= 3
#  (O) [option O] lacunary condition for each parallel class: prod_k (z+k)^{w_k} = z^q A + B, deg B <= m-q, where w_k is the
#      weight of the k-th line of the class;  (Z) [option Z] the same for the pencil at (0,0) with x=0 at infinity
#  (F) [option F] for every Z as in (P): the weight function on the pencil at Z is lacunary with respect to every weight-0 line
#      through Z taken as the line at infinity  [Lemma (Redei) in the tex file]
#  (R) [option R, with CASE] orbit ordering: no point Z as in (P) has a pencil configuration in an orbit of index < CASE
#  (E0) [env EMAX] sum_Y (mu(Y)-1) <= EMAX;  (B3) [option B] triple points have >= 4 bare lines  (q=9, m=15 only; not used for m=16)
#  symmetry breaking: the lines x=0, y=0 (and x=y if 2q-m>=3) have weight 0   [AGL(2,q) is transitive on such triples]
#  optional: J = sum_Y C(mu(Y),2) <= Jmax.
# usage: G2_q9_planar_sat.py q m profilefile [options among P,T,S,O,Z,F; default PTS] [Jmax] [solver name, default cadical153] [mumax]
# profile file: lines "s : w1 w2 ..." = profile (weights of the non-tangent lines) at a point of a minimal blocking set of size s.
import sys, time, os
from pysat.solvers import Solver
q=int(sys.argv[1]); m=int(sys.argv[2]); r=m-q
OPT=sys.argv[4] if len(sys.argv)>4 else 'PTS'
if 'P' not in OPT: assert 'T' not in OPT and 'S' not in OPT
Jmax=int(sys.argv[5]) if len(sys.argv)>5 else -1
SOLVER=sys.argv[6] if len(sys.argv)>6 else 'cadical153'
base=[]
for l in open(sys.argv[3]):
    l=l.split('#')[0].strip()
    if l:
        s,p=l.split(':'); base.append((int(s),tuple(sorted(map(int,p.split()),reverse=True))))
smin=min(s for s,_ in base)
mumax=int(sys.argv[7]) if len(sys.argv)>7 else m-smin+2
tmin=2*q-m
def addunits(p,k):
    res=set()
    def rec(p,k):
        if k==0: res.add(tuple(sorted([x for x in p if x>0],reverse=True))); return
        for i in range(q+1):
            p2=list(p); p2[i]+=1; rec(p2,k-1)
    rec(list(p)+[0]*(q+1-len(p)),k); return res
prof=set()
for s,p in base:
    if s<=m+1:
        assert sum(p)==s-1
        for p2 in addunits(p,m+1-s):
            if max(p2)<=r and len(p2)<=q+1-tmin: prof.add((p2,s))
prof=sorted(prof)
print("profiles (profile, size of B'):",prof,"options",OPT,flush=True)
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
add=[[A(a,b) for b in range(q)] for a in range(q)]; mul=[[M(a,b) for b in range(q)] for a in range(q)]
neg1=[a for a in range(q) if add[a][1]==0][0]
pts=[(x,y) for x in range(q) for y in range(q)]
dirs=[(1,t) for t in range(q)]+[(0,1)]       # the line  u*x+v*y=k  has direction index of (u,v)
def lineval(di,i): return add[mul[dirs[di][0]][pts[i][0]]][mul[dirs[di][1]][pts[i][1]]]
lines=[[[i for i in range(len(pts)) if lineval(di,i)==k] for k in range(q)] for di in range(q+1)]
top=0
def nv():
    global top; top+=1; return top
cl=[]
X=[[nv() for k in range(mumax)] for _ in pts]          # X[i][k] <-> mu(pts[i]) >= k+1
for i in range(len(pts)):
    for k in range(1,mumax): cl.append([-X[i][k],X[i][k-1]])
def counter(lits,kmax):
    # c[j] (j=0..kmax) is a literal / constant equivalent to "at least j of lits are true"
    prev=[True]+[False]*kmax
    for x in lits:
        cur=[True]
        for j in range(1,kmax+1):
            a=prev[j]; b=prev[j-1]              # cur_j <-> a or (x and b)
            if b is False: cur.append(a); continue
            if a is True: cur.append(True); continue
            v=nv()
            if b is True:
                if a is False: cl.append([-v,x]); cl.append([v,-x])
                else: cl.append([-v,a,x]); cl.append([v,-a]); cl.append([v,-x])
            else:
                if a is False: cl.append([-v,x]); cl.append([-v,b]); cl.append([v,-x,-b])
                else: cl.append([-v,a,x]); cl.append([-v,a,b]); cl.append([v,-a]); cl.append([v,-x,-b])
            cur.append(v)
        prev=cur
    return prev
def force(l,val):
    if l is True or l is False:
        if l!=val: cl.append([])
    else: cl.append([l if val else -l])
def imp(s,l,val):      # s -> (l == val)
    if l is True or l is False:
        if l!=val: cl.append([-s])
    else: cl.append([-s,l if val else -l])
allx=[v for row in X for v in row]
c=counter(allx,m+1); force(c[m],True); force(c[m+1],False)
Wt=[]   # Wt[di][k][j] <-> weight of line (di,k) >= j
for di in range(q+1):
    row=[]
    for line in lines[di]:
        c=counter([v for i in line for v in X[i]],r+1); force(c[r+1],False); row.append(c)       # (A)
    Wt.append(row)
    c=counter([row[k][1] for k in range(q)],r+2); force(c[r+2],False)                             # (B)
if Jmax>=0:
    lits=[]
    for i in range(len(pts)):
        for k in range(1,mumax): lits+=[X[i][k]]*k
    c=counter(lits,Jmax+1); force(c[Jmax+1],False)
EMAX=os.environ.get('EMAX')        # (E0) sum_Y (mu(Y)-1) <= EMAX  [for m=16 the run uses EMAX=1: note, Theorem 4.6(d)]
if EMAX is not None:
    c=counter([X[i][k] for i in range(len(pts)) for k in range(1,mumax)],int(EMAX)+1); force(c[int(EMAX)+1],False)
if 'B' in OPT and mumax>=3:
    # (B3) [q=9, m=15 only; not used for m=16] a point of multiplicity 3 lies on at least four lines containing no other point of S
    assert q==9 and m==15
    for i in range(len(pts)):
        thr_=[Wt[di][lineval(di,i)] for di in range(q+1)]
        c=counter([-t_[4] for t_ in thr_],4); cl.append([-X[i][2],c[4]])
G=[[nv() for _ in dirs] for _ in pts]     # G[i][di]: the line through pts[i] with direction di is a trace line of a pair through pts[i]
if 'T' in OPT and mumax>=2:
    for i in range(len(pts)): cl.append([-X[i][1]]+G[i])
BAER=[]
if 'S' in OPT and q==9:
    inv=[0]+[[b for b in range(q) if mul[a][b]==1][0] for a in range(1,q)]
    def normp(a,b): return (1,mul[inv[a]][b]) if a else (0,1)
    bs=set()
    for a in range(q):
        for b in range(q):
            for c_ in range(q):
                for d in range(q):
                    if add[mul[a][d]][mul[neg1][mul[b][c_]]]==0: continue
                    bs.add(frozenset(dirs.index(normp(add[mul[a][u]][mul[b][v]],add[mul[c_][u]][mul[d][v]])) for (u,v) in [(1,0),(1,1),(1,2),(0,1)]))
    BAER=[sorted(x) for x in bs]; assert len(BAER)==30
maxexc=max([m+1-s for _,s in prof]+[0])
for i in range(len(pts)):
    thr=[Wt[di][lineval(di,i)] for di in range(q+1)]
    N=[None]+[counter([t[j] for t in thr],q+1) for j in range(1,r+1)]      # N[j][c] <-> at least c lines through Z of weight >= j
    if 'T' in OPT and mumax>=2:
        tl=[G[i2][di] for i2 in range(len(pts)) if i2!=i for di in range(q+1) if lineval(di,i)==lineval(di,i2)]
        assert len(tl)==len(pts)-1
        TC=counter(tl,maxexc+1)
    sels=[]
    for (p,s) in prof:
        sv=nv(); sels.append(sv)
        for j in range(1,r+1):
            cnt=sum(1 for w in p if w>=j)
            if cnt>=1: imp(sv,N[j][cnt],True)
            if cnt+1<=q+1: imp(sv,N[j][cnt+1],False)
        if 'T' in OPT and mumax>=2: imp(sv,TC[m+1-s+1],False)
        if BAER and s==13:
            bl=[]
            for sub in BAER:
                b=nv(); bl.append(b)
                for di in sub: imp(b,thr[di][3],True)
            cl.append([-sv]+bl)
    if 'P' in OPT: cl.append([X[i][0]]+([N[1][q+1]] if N[1][q+1] is not True else [])+sels)       # (P)
# (O) lacunary patterns of parallel classes:  prod_k (z+k)^{w_k} = z^q A(z) + B(z), deg B <= m-q   [Corollary L / Theorem Omega]
def pmul(f,k):
    g=[0]*(len(f)+1)
    for i,c in enumerate(f):
        g[i+1]=add[g[i+1]][c]; g[i]=add[g[i]][mul[c][k]]
    return g
PATT=[]
def rec(k,left,f,w):
    if k==q:
        if left==0 and all(f[d]==0 for d in range(m-q+1,q)): PATT.append(tuple(w))
        return
    for a in range(0,min(r,left)+1):
        g=f
        for _ in range(a): g=pmul(g,k)
        rec(k+1,left-a,g,w+[a])
rec(0,m,[1],[])
print("lacunary patterns:",len(PATT),"profile multisets:",sorted(set(tuple(sorted([x for x in w if x],reverse=True)) for w in PATT)),flush=True)
if 'O' in OPT:
    for di in range(q+1):
        # decision-tree (trie) encoding over k=0..q-1 of the allowed weight vectors
        node={():None}
        sels=[]
        for w in PATT:
            sv=nv(); sels.append(sv)
            for k in range(q):
                c=Wt[di][k]
                if w[k]>=1: imp(sv,c[w[k]],True)
                if w[k]+1<=r+1: imp(sv,c[w[k]+1],False)
        cl.append(sels)
if 'Z' in OPT:
    # the same lacunary condition for the pencil at Z=(0,0) with the weight-0 line x=0 (direction (1,0)) at infinity:
    # the line u*x+v*y=0 with (u,v)=(t,1), t in F_q, has coordinate t
    sels=[]
    for w in PATT:
        sv=nv(); sels.append(sv)
        for t in range(q):
            c=Wt[dirs.index((1,[b for b in range(q) if mul[t][b]==1][0]) if t else (0,1))][0]
            if w[t]>=1: imp(sv,c[w[t]],True)
            if w[t]+1<=r+1: imp(sv,c[w[t]+1],False)
    cl.append(sels)
# (F) pencil family: weight functions w on the q+1 directions (u,v) in PG(1,q) with at least one zero such that for EVERY zero
#     direction n0 the pattern of w in an affine coordinate with n0 at infinity is lacunary.
if 'F' in OPT:
    inv_=[0]+[[b for b in range(q) if mul[a][b]==1][0] for a in range(1,q)]
    neg_=[[b for b in range(q) if add[a][b]==0][0] for a in range(q)]
    PS=set(PATT)
    def coord(n0,d):   # affine coordinate of direction d=(u,v) when n0=(u0,v0) is at infinity:  (a*u+b*v)/(u0*v-v0*u)
        (u0,v0)=n0; (u,v)=d
        den=add[mul[u0][v]][neg_[mul[v0][u]]]; assert den
        a,b=(1,0) if u0 else (0,1)      # a*u0+b*v0 != 0, so d -> coord is a bijection PG(1,q)\\{n0} -> F_q (Moebius)
        return mul[add[mul[a][u]][mul[b][v]]][inv_[den]]
    FAM=set()
    def okcfg(w):
        for i0 in range(q+1):
            if w[i0]==0:
                pat=[0]*q
                for i in range(q+1):
                    if i!=i0: pat[coord(dirs[i0],dirs[i])]=w[i]
                if tuple(pat) not in PS: return False
        return True
    nall=0
    for i0 in range(q+1):
        for pat in PATT:
            w=[0]*(q+1)
            for i in range(q+1):
                if i!=i0: w[i]=pat[coord(dirs[i0],dirs[i])]
            w=tuple(w)
            if w in FAM: continue
            nall+=1
            if okcfg(w): FAM.add(w)
    FAM=sorted(FAM)
    CASE=os.environ.get('CASE')
    if CASE is not None:
        # orbits of the pencil family under PGammaL(2,q) acting on the directions (u,v) -> (u,v)M (and Frobenius);
        # every such permutation of the pencil at (0,0) is induced by a semilinear automorphism of AG(2,q) fixing (0,0),
        # and all constraints are invariant; some Z as in (P) exists (Jamison), and by translation Z=(0,0).
        prim=[g for g in range(2,q) if len(set([g]+[__import__('functools').reduce(lambda x,_:mul[x][g],range(k),g) for k in range(1,q-1)]))==q-1][0]
        def normd(u,v):
            if u: return (1,mul[inv_[u]][v])
            return (0,1)
        def act(Mx):
            (a,b,c,d)=Mx
            return [dirs.index(normd(add[mul[u][a]][mul[v][c]],add[mul[u][b]][mul[v][d]])) for (u,v) in dirs]
        gens=[act((1,1,0,1)),act((prim,0,0,1)),act((0,1,1,0))]
        if q==9:
            fr=lambda x: mul[mul[x][x]][x]
            gens.append([dirs.index(normd(fr(u),fr(v))) for (u,v) in dirs])
        seen=set(); REPS=[]; ORBS={}
        for w in FAM:
            if w in seen: continue
            orb={w}; stack=[w]
            while stack:
                x=stack.pop()
                for gp in gens:
                    y=[0]*(q+1)
                    for i in range(q+1): y[gp[i]]=x[i]
                    y=tuple(y)
                    if y not in orb: orb.add(y); stack.append(y)
            seen|=orb; REPS.append((max(orb),len(orb))); ORBS[max(orb)]=orb
        REPS.sort(reverse=True)
        ORBIDX={}
        for oi,(mx,n_) in enumerate(REPS):
            for w_ in ORBS[mx]: ORBIDX[w_]=oi
        print(f"{len(REPS)} orbits of pencil configurations; sizes {[n_ for _,n_ in REPS]}",flush=True)
        if CASE=='count': sys.exit(0)
        # orbit ordering: Z=(0,0) is chosen as a point of T whose configuration lies in the orbit of smallest index CASE;
        # hence no point of T has a configuration in an orbit of smaller index
        if 'R' in OPT:
            FAM=sorted(w_ for w_ in FAM if ORBIDX[w_]>=int(CASE)); print('orbit ordering: family restricted to',len(FAM),'configurations',flush=True)
    # minimised decision diagram over directions 0..q
    memo={}; nodes=[]   # nodes: (level, {weight: child or -1(accept)})
    def build(level,sufs):
        key=(level,sufs)
        if key in memo: return memo[key]
        if level==q+1: memo[key]=-1; return -1
        ch={}
        for a in sorted(set(s_[0] for s_ in sufs)):
            ch[a]=build(level+1,frozenset(s_[1:] for s_ in sufs if s_[0]==a))
        nodes.append((level,ch)); memo[key]=len(nodes)-1; return len(nodes)-1
    root=build(0,frozenset(FAM))
    print(f"pencil family: {len(FAM)} configurations (of {nall} candidates), decision diagram with {len(nodes)} nodes",flush=True)
    for i in range(len(pts)):
        thr=[Wt[di][lineval(di,i)] for di in range(q+1)]
        allocc=counter([t[1] for t in thr],q+1)[q+1]
        y=[nv() for _ in nodes]
        cl.append([X[i][0],allocc,y[root]])
        for nd,(level,ch) in enumerate(nodes):
            c=thr[level]
            for a in range(0,r+1):
                clause=[-y[nd]]
                if a>=1: clause.append(-c[a])
                if a+1<=r+1 and c[a+1] is not False: clause.append(c[a+1])
                if a in ch:
                    if ch[a]==-1: continue
                    clause.append(y[ch[a]])
                cl.append(clause)
CASE=os.environ.get('CASE') if 'F' in OPT else None     # CASE=i : fix the pencil configuration at (0,0) to the i-th orbit representative (needs F)
if CASE is None:
    force(Wt[dirs.index((1,0))][0][1],False); force(Wt[dirs.index((0,1))][0][1],False)
    if tmin>=3: force(Wt[dirs.index((1,neg1))][0][1],False)
else:
    w0=REPS[int(CASE)][0]; print("CASE",CASE,"configuration at (0,0):",w0,flush=True)
    cl.append([-X[0][0]]); assert pts[0]==(0,0)
    for di in range(q+1):
        c=Wt[di][0]; assert lineval(di,0)==0
        if w0[di]>=1: force(c[w0[di]],True)
        force(c[w0[di]+1],False)
print(f"q={q} m={m} mumax={mumax} Jmax={Jmax} solver={SOLVER} vars={top} clauses={len(cl)}",flush=True)
t0=time.time(); S=Solver(name=SOLVER,bootstrap_with=cl)
if os.environ.get('ALLSAT'):
    # enumerate all weight functions mu satisfying the model (blocking clauses on the X variables); output file ALLSAT
    nsol=0; fo=open(os.environ['ALLSAT'],'w')
    while S.solve():
        mod=set(l for l in S.get_model() if l>0)
        mu={pts[i]:sum(1 for v in X[i] if v in mod) for i in range(len(pts)) if X[i][0] in mod}
        fo.write(repr(sorted(mu.items()))+"\n"); fo.flush(); nsol+=1
        S.add_clause([(-v if v in mod else v) for row in X for v in row])
    print(f"ALLSAT q={q} m={m} options={OPT} Jmax={Jmax} CASE={CASE}: {nsol} solutions, complete ({time.time()-t0:.1f}s)",flush=True); sys.exit(0)
res=S.solve()
print(f"RESULT q={q} m={m} options={OPT} Jmax={Jmax}: {'SAT' if res else 'UNSAT'} ({time.time()-t0:.1f}s)",flush=True)
if res:
    mod=set(l for l in S.get_model() if l>0)
    mu={pts[i]:sum(1 for v in X[i] if v in mod) for i in range(len(pts)) if X[i][0] in mod}
    print("solution mu =",mu)
    # independent check of (A),(B),(P) for the returned weight function
    w=lambda di,k: sum(mu.get(pts[i],0) for i in lines[di][k])
    assert sum(mu.values())==m and all(w(di,k)<=r for di in range(q+1) for k in range(q))
    assert all(sum(1 for k in range(q) if w(di,k)==0)>=2*q-1-m for di in range(q+1))
    plist=set(p for p,_ in prof)
    for i in range(len(pts)):
        if pts[i] in mu: continue
        ws=[w(di,lineval(di,i)) for di in range(q+1)]
        if 0 in ws and 'P' in OPT: assert tuple(sorted([x for x in ws if x],reverse=True)) in plist
    print("solution verified against (A),(B),(M)"+(",(P)" if 'P' in OPT else ""))
