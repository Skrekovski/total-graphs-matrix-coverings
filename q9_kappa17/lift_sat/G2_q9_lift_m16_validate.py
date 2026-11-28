#!/usr/bin/env python3
# G2_q9_lift_m16_validate.py -- validation of the new constraints J, X, V of G2_q9_lift_sat_m16.py.
#  Test 1 (encoding fidelity): for explicit sets D (random, structured, perturbed coverings) the quantities J, E, E*, numbers of
#     quadruple / triple points and planes, max multiplicities, and the truth of (S5) (primal and dual) are computed by
#     INDEPENDENT brute force in PG(3,q) (points as normalised 4-vectors, planes as normal vectors), and compared with the SAT
#     encoding with all y-variables fixed to D (no covering clauses, no normalisation): the encoding must be SAT with the bounds
#     equal to the true values and UNSAT when any single bound is lowered by 1; option V must be SAT iff (S5) and its dual hold.
#  Test 2 (positive controls for V, which is valid for every covering and every m): known coverings with 2q-1 elements
#     (cone covering {kE11} u {kE21}, canonical D_0={0} u {xE11} u {xE12}, scalars-type) satisfy V; the lifting problem of their
#     first columns with option V is SAT and returns a verified covering.
#  Test 3: lifting with option V agrees with plain lifting (only (C)) on random first-column multisets for (q,m)=(4,7),(5,9).
# usage: G2_q9_lift_m16_validate.py [quick]
import sys, random, itertools, time
from collections import Counter
from pysat.solvers import Solver
import G2_q9_lift_sat_m16 as L
random.seed(20261126)
QUICK=len(sys.argv)>1

def brute(D,q):
    """independent computation in PG(3,q).  D: list of (a,b) (columns).  returns dict of statistics."""
    add,mul,inv,sub=L.add,L.mul,L.inv,L.sub
    m=len(D)
    def norm(p):
        for c in p:
            if c: ic=inv[c]; return tuple(mul[ic][x] for x in p)
    pv=[(1,t) for t in range(q)]+[(0,1)]
    def stats(D):
        mem=[]      # members as sets of points
        for (a,b) in D:
            pts=set()
            for v in pv:
                w=(add[mul[a[0]][v[0]]][mul[b[0]][v[1]]],add[mul[a[1]][v[0]]][mul[b[1]][v[1]]])
                pts.add(norm(v+w))
            assert len(pts)==q+1; mem.append(pts)
        mult=Counter(p for s in mem for p in s)
        E=sum(k-1 for k in mult.values()); quad=sum(1 for k in mult.values() if k>=4); trip=sum(1 for k in mult.values() if k>=3)
        mx=max(mult.values())
        # per plane through L: the plane <L,(v,*)> is determined by the direction v=norm of first two coordinates
        Eplane=Counter()
        for p,k in mult.items():
            Eplane[norm(p[:2])]+=k-1
        Ediff=E-min(Eplane.get(v,0) for v in pv)
        n1=sum(1 for v in pv if Eplane.get(v,0)<=1); n2=sum(1 for v in pv if Eplane.get(v,0)<=2)
        # (S5): planes h.(x)=0 not containing L (h_w != 0)
        viol=False
        S=set(mult)
        hs=set()
        for h in itertools.product(range(q),repeat=4):
            if h[2]==0 and h[3]==0: continue
            hs.add(norm(h))
        for h in hs:
            inpl=[p for p in S if add[add[mul[h[0]][p[0]]][mul[h[1]][p[1]]]][add[mul[h[2]][p[2]]][mul[h[3]][p[3]]]]==0]
            # lines of the plane through R=plane n L: R=(0,0,u); the line R+P consists of points with the same (p0:p1)
            lines=set(norm(p[:2]) for p in inpl)
            if len(lines)==q+1: continue                 # no free line through R in this plane
            exc=m-len(inpl)                              # no member lies in the plane (it would meet every line through R)
            assert not any(s<=set(inpl) for s in mem)
            if len(lines)+exc>m-q+1: viol=True
        return dict(E=E,quad=quad,trip=trip,mx=mx,Ediff=Ediff,viol=viol,n1=n1,n2=n2)
    det=lambda d,e: sub(mul[sub(d[0][0],e[0][0])][sub(d[1][1],e[1][1])],mul[sub(d[0][1],e[0][1])][sub(d[1][0],e[1][0])])
    J=sum(1 for i in range(m) for j in range(i) if det(D[i],D[j])==0)
    P=stats(D); Dt=[((a[0],b[0]),(a[1],b[1])) for (a,b) in D]; Q=stats(Dt)
    return dict(J=J,E=P['E'],ES=Q['E'],quad=P['quad'],quads=Q['quad'],trip=P['trip'],trips=Q['trip'],mx=P['mx'],mxs=Q['mx'],
                Ediff=P['Ediff'],Ediffs=Q['Ediff'],n1=min(P['n1'],Q['n1']),n2=min(P['n2'],Q['n2']),viol=P['viol'],viols=Q['viol'])

def brute_tight(D,q,defect):
    """independent check of (E) (defect=0) / (e) (defect=1) in PG(3,q): for every line g of rho_1 (first-column plane) meeting L,
    g != L, met by exactly m-q-defect members, every point w of g\\L on no member, and every plane sigma through g, sigma != rho_1,
    containing no member: the q+defect members not meeting g meet sigma in points lying on exactly q distinct lines through w
    (and, for defect=1, no line carries three).  Returns (holds, number of triples (g,w,sigma) examined)."""
    add,mul,inv,sub=L.add,L.mul,L.inv,L.sub
    m=len(D)
    def norm(p):
        for c in p:
            if c: ic=inv[c]; return tuple(mul[ic][x] for x in p)
    pv=[(1,t) for t in range(q)]+[(0,1)]
    mem=[]
    for (a,b) in D:
        mem.append(set(norm(v+(add[mul[a[0]][v[0]]][mul[b[0]][v[1]]],add[mul[a[1]][v[0]]][mul[b[1]][v[1]]])) for v in pv))
    S=set().union(*mem)
    inc=lambda h,p: add[add[mul[h[0]][p[0]]][mul[h[1]][p[1]]]][add[mul[h[2]][p[2]]][mul[h[3]][p[3]]]]==0
    planes=set(norm(h) for h in itertools.product(range(q),repeat=4) if any(h))
    def span(P,Q):
        return frozenset([norm(P)]+[norm(tuple(add[mul[t][P[i]]][Q[i]] for i in range(4))) for t in range(q)])
    ok=True; ntr=0
    # affine lines of rho_1: {(1,0,w1,w2): u1 w1+u2 w2=k}
    for u in pv:
        for k in range(q):
            g=[(1,0,w1,w2) for w1 in range(q) for w2 in range(q) if add[mul[u[0]][w1]][mul[u[1]][w2]]==k]
            on=[i for i in range(m) if any(pt in mem[i] for pt in g)]
            if len(on)!=m-q-defect: continue
            off=[i for i in range(m) if i not in on]
            for h in planes:
                if h==(0,1,0,0) or not all(inc(h,pt) for pt in g): continue
                if any(all(inc(h,pt) for pt in mem[i]) for i in range(m)): continue
                pts=[[pt for pt in mem[i] if inc(h,pt)][0] for i in off]
                for w in g:
                    if w in S: continue
                    ntr+=1
                    cnt=Counter(span(w,pt) for pt in pts)
                    if len(cnt)!=q or max(cnt.values())>2: ok=False
    return ok,ntr

def fixed_sat(D,OPT,par):
    """SAT status of the constraint set OPT with the second columns fixed to D (no (C), no normalisation)."""
    mu=sorted(Counter(a for a,_ in D).items())
    cl,nvars,y,z,a=L.build(mu,OPT,par=par,cover=False,sym=False)
    pool={}
    for (aa,bb) in D: pool.setdefault(aa,[]).append(bb)
    units=[]
    for i in range(L.m):
        b=pool[a[i]].pop(); units.append(y[i][L.VI[b]])
    S=Solver(name='cadical153',bootstrap_with=cl); res=S.solve(assumptions=units); S.delete(); return res

def rand_D(q,m,kind):
    V=L.vecs
    if kind==0: return [(random.choice(V),random.choice(V)) for _ in range(m)]
    if kind==1:       # many coincidences: few distinct columns
        A=random.sample(V,4); B=random.sample(V,3)
        return [(random.choice(A+V[:6]),random.choice(B+V[:3])) for _ in range(m)]
    if kind==2:       # perturbed cone covering (truncated / padded to m)
        D=[((k,0),(0,0)) for k in range(q)]+[((0,k),(0,0)) for k in range(1,q)]
        D=D[:m] if len(D)>=m else D+[(random.choice(V),random.choice(V)) for _ in range(m-len(D))]
        for _ in range(random.randint(0,3)):
            D[random.randrange(m)]=(random.choice(V),random.choice(V))
        return D
    if kind==4:       # a covering with 2q-1 elements, truncated to m, with 0 or 1 or 2 members replaced
        D=list(random.choice(coverings(q))[1])
        random.shuffle(D); D=D[:m]
        while len(D)<m: D.append((random.choice(V),random.choice(V)))
        for _ in range(random.choice([0,1,1,2])):
            a,b=D[random.randrange(m)]; t=random.randrange(4)
            D[random.randrange(m)]=[(a,random.choice(V)),(random.choice(V),b),((a[0],random.randrange(q)),(b[0],random.randrange(q))),(random.choice(V),random.choice(V))][t]
        return D
    if kind==3:       # pencil-like: several members through common points and in common planes
        D=[]
        while len(D)<m:
            a=random.choice(V); b=random.choice(V)
            D.append((a,b))
            if len(D)<m and random.random()<.7: D.append((a,random.choice(V)))                 # same first column: common point
            if len(D)<m and random.random()<.7:                                                # same first row: common plane
                D.append(((a[0],random.randrange(q)),(b[0],random.randrange(q))))
        return D[:m]

def test1(q,m,N,withV=True):
    L.setup(q,m); big=10**6; nV=[0,0,0,0]; t0=time.time()
    for it in range(N):
        D=rand_D(q,m,it%5 if it%2 else 4)
        if len(set(a for a,_ in D))<2: continue
        st=brute(D,q)
        base=dict(JMAX=st['J'],EG=st['E'],ES=st['ES'],QUAD=max(st['quad'],st['quads']),TRIP=max(st['trip'],st['trips']),
                  MUG=max(st['mx'],st['mxs']),EDIFF=max(st['Ediff'],st['Ediffs']),VDEPTH=99,CAP=L.m)
        assert fixed_sat(D,'JX',base), ("true values rejected",D,st)
        # lower each bound separately
        for key in ('JMAX','EG','ES'):
            p2=dict(base); p2[key]-=1
            if p2[key]<0: continue
            assert not fixed_sat(D,'JX',p2), (key,"lowered bound accepted",D,st)
        if st['quad']==st['quads']==base['QUAD'] and base['QUAD']>0 or (base['QUAD']>0):
            p2=dict(base); p2['QUAD']-=1; assert not fixed_sat(D,'X',p2), ("QUAD",D,st)
        if base['TRIP']>0:
            p2=dict(base); p2['TRIP']-=1; assert not fixed_sat(D,'X',p2), ("TRIP",D,st)
        if base['MUG']>1:
            p2=dict(base); p2['MUG']-=1; p2['EG']=p2['ES']=big; p2['QUAD']=p2['TRIP']=big; assert not fixed_sat(D,'X',p2), ("MUG",D,st)
        if base['EDIFF']>0:
            p2=dict(base); p2['EDIFF']-=1; p2['EG']=max(st['E'],st['ES']); p2['ES']=p2['EG']
            # E-E_rho bound is only encoded relative to E<=EG; with EG=ES=max it must reject iff the lowered bound is violated
            exp_ok=(st['Ediff']<=p2['EDIFF'] and st['Ediffs']<=p2['EDIFF'])
            assert fixed_sat(D,'X',p2)==exp_ok, ("EDIFF",D,st)
        # option D: number of planes (directions) with excess <= 1, <= 2
        p2=dict(base); p2['D1']=st['n1']; p2['D2']=st['n2']; assert fixed_sat(D,'XD',p2), ("D: true values rejected",D,st)
        if st['n1']<q+1:
            p2=dict(base); p2['D1']=st['n1']+1; p2['D2']=0; assert not fixed_sat(D,'XD',p2), ("D1",D,st)
        if st['n2']<q+1:
            p2=dict(base); p2['D2']=st['n2']+1; p2['D1']=0; assert not fixed_sat(D,'XD',p2), ("D2",D,st)
        if withV:
            none=dict(JMAX=big,EG=big,ES=big,QUAD=big,TRIP=big,MUG=big,EDIFF=big,VDEPTH=99,CAP=L.m)
            res=fixed_sat(D,'V',none); exp=not (st['viol'] or st['viols'])
            assert res==exp, ("V mismatch",D,st,res)
            assert fixed_sat(D,'v',none)==(not st['viol']), ("V primal form mismatch",D,st)
            assert fixed_sat(D,'w',none)==(not st['viols']), ("V dual form mismatch",D,st)
            nV[(2 if st['viol'] else 0)+(1 if st['viols'] else 0)]+=1
    print(f"test1 q={q} m={m}: {N} sets D, J/X/D encoding agrees with brute force; V, and its primal and dual forms separately, agree "
          f"(holds: {nV[0]}, only dual violated: {nV[1]}, only primal violated: {nV[2]}, both: {nV[3]})  [{time.time()-t0:.0f}s]",flush=True)

def coverings(q):
    cone=[((k,0),(0,0)) for k in range(q)]+[((0,k),(0,0)) for k in range(1,q)]            # {kE11} u {kE21}
    d0=[((0,0),(0,0))]+[((x,0),(0,0)) for x in range(1,q)]+[((0,0),(x,0)) for x in range(1,q)]   # {0} u {xE11} u {xE12}
    return [('cone',cone),('D_0',d0),('cone^T',[((a[0],b[0]),(a[1],b[1])) for a,b in cone]),('D_0^T',[((a[0],b[0]),(a[1],b[1])) for a,b in d0])]

def test2(q):
    m=2*q-1; L.setup(q,m); big=10**6
    none=dict(JMAX=big,EG=big,ES=big,QUAD=big,TRIP=big,MUG=big,EDIFF=big,VDEPTH=99,CAP=L.m)
    for name,D in coverings(q):
        assert L.verify_cover(D), name
        st=brute(D,q); assert not st['viol'] and not st['viols'], (name,"brute force: S5 violated by a covering?!")
        assert fixed_sat(D,'V',none), (name,"V rejects a covering")
        mu=sorted(Counter(a for a,_ in D).items())
        cl,nvars,y,z,a=L.build(mu,'V',par=none)
        S=Solver(name='cadical153',bootstrap_with=cl); res=S.solve(); assert res, (name,"lift with V UNSAT")
        mod=set(l for l in S.get_model() if l>0)
        D2=[(a[i],L.vecs[[bi for bi in range(q*q) if y[i][bi] in mod][0]]) for i in range(m)]
        assert L.verify_cover(D2); S.delete()
        print(f"test2 q={q} m={m} {name}: covering satisfies V (brute force and encoding); lift with V SAT, covering verified",flush=True)

def test3(q,m,N):
    L.setup(q,m); big=10**6
    none=dict(JMAX=big,EG=big,ES=big,QUAD=big,TRIP=big,MUG=big,EDIFF=big,VDEPTH=99,CAP=L.m); ns=0; nt=0; stat={}
    for it in range(N):
        if it%3==0: pts=random.sample(L.vecs,m)
        else: pts=[random.choice(L.vecs) for _ in range(m)]
        if it%4==1:      # near-cone first columns (often liftable)
            pts=[(k,0) for k in range(q)]+[(0,k) for k in range(1,q)]
            for _ in range(random.randint(0,2)): pts[random.randrange(m)]=random.choice(L.vecs)
        if it%4==2:      # force a line with exactly m-q-1 members (near-tight) and one with m-q
            pts=[(0,random.randrange(q)) for _ in range(m-q-1)]+[(random.randrange(1,q),random.randrange(q)) for _ in range(q+1)]
        if it%4==3:
            pts=[(0,random.randrange(q)) for _ in range(m-q-1)]+[(k,0) for k in range(1,q)]+[(random.randrange(1,q),random.randrange(q)) for _ in range(2)]
        if len(set(pts))<2: continue
        mu=sorted(Counter(pts).items()); out=[]
        for OPT in ('','V','Ee','EeV'):
            cl,nvars,y,z,a=L.build(mu,OPT,par=none)
            S=Solver(name='cadical153',bootstrap_with=cl); out.append(S.solve())
            if OPT=='' and out[0]:
                mod=set(l for l in S.get_model() if l>0)
                Dfound=[(a[i],L.vecs[[bi for bi in range(q*q) if y[i][bi] in mod][0]]) for i in range(m)]
            S.delete()
        assert len(set(out))==1, ("V / E / e changes the answer",mu,out); ns+=out[0]
        if out[0]:
            # the covering found by PLAIN lifting satisfies (E),(e) (theorem, checked by brute force) and the encoding accepts it;
            # perturbed sets: encoding == brute force
            assert L.verify_cover(Dfound)
            for trial in range(6):
                D=list(Dfound)
                if trial:
                    i_=random.randrange(m); D[i_]=(D[i_][0],random.choice(L.vecs))
                for (opt,df) in (('E',0),('e',1)):
                    hold,ntr=brute_tight(D,q,df)
                    if trial==0: assert hold, ("a covering violates (E)/(e)?!",opt,D)
                    assert fixed_sat(D,opt,none)==hold, ("E/e encoding mismatch",opt,D)
                    stat[(opt,hold,ntr>0)]=stat.get((opt,hold,ntr>0),0)+1
        nt+=any(sum(k_ for pt,k_ in mu if L.dot(p,pt)==c)==m-q-1 for p in L.dirs for c in range(q))
    print(f"test3 q={q} m={m}: {N} random first-column multisets, lifting with V, with Ee, with EeV == plain lifting ({ns} liftable; {nt} instances have a near-tight line)",flush=True)
    print(f"      E/e encoding vs brute force on the coverings found and perturbations, (option, holds, nontrivial): count = {sorted(stat.items())}",flush=True)

if __name__=="__main__":
    test1(4,7,40 if QUICK else 300); test1(5,9,40 if QUICK else 300); test1(5,8,20 if QUICK else 200)
    test2(4); test2(5)
    test3(4,7,30 if QUICK else 120); test3(5,9,20 if QUICK else 80)
    test1(9,16,4 if QUICK else 10,withV=True)
    test2(9)
    print("ALL VALIDATION TESTS PASSED",flush=True)
