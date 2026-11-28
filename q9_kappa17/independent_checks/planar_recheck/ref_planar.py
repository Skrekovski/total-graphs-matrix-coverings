# Independent re-check of the planar model PM(9,16) (../../planar/G2_q9_planar_sat.py) -- written from scratch, shares no code with it.
# Usage (from any directory): python3 ref_planar.py orbits | python3 ref_planar.py | python3 ref_planar.py perturb CASE | python3 ref_planar.py assume CASE OPTS NTESTS
# Part 1: pencil family FAM, its PGammaL(2,9) orbits (count, sizes, order, representatives).
# Part 2: independent constraint checker; ALLSAT sets of cases 20,56,71 vs. all normalised AGammaL images of the class reps.
import sys, ast, itertools, collections, pickle, os, tempfile
HERE=os.path.dirname(os.path.abspath(__file__)); REPO=os.path.join(HERE,'..','..')
PROF=os.path.join(REPO,'planar','profiles_relax17.txt'); CLS=os.path.join(REPO,'classes')+os.sep
import numpy as np
q=9; m=16; r=m-q
# GF(9) = F3[i]/(i^2+1); element a0+3*a1 <-> a0 + a1 i  (same labelling as the project, needed to compare coordinates)
def el(a): return (a%3, a//3)
def lab(t): return t[0]%3+3*(t[1]%3)
def fadd(a,b): x,y=el(a); u,v=el(b); return lab((x+u,y+v))
def fmul(a,b): x,y=el(a); u,v=el(b); return lab((x*u-y*v, x*v+y*u))
def fneg(a): x,y=el(a); return lab((-x,-y))
F=range(9)
ADD=[[fadd(a,b) for b in F] for a in F]; MUL=[[fmul(a,b) for b in F] for a in F]
INV=[None]+[next(b for b in F if MUL[a][b]==1) for a in range(1,9)]
NEG=[fneg(a) for a in F]
assert all(MUL[a][INV[a]]==1 for a in range(1,9))
# field sanity: distributivity, i^2=-1, multiplicative group cyclic of order 8
assert all(MUL[a][ADD[b][c]]==ADD[MUL[a][b]][MUL[a][c]] for a in F for b in F for c in F)
def frob(a): return MUL[MUL[a][a]][a]
# ---- lacunarity for m=16, q=9: the only coefficient to vanish is z^8 (m-q+1=8..q-1=8), i.e. e_8 of the roots
def e8_zero(mult):   # mult: dict field elem -> multiplicity, total 16
    # coefficients of prod (z - a)^k ; poly as list low->high
    p=[1]
    for a,k in mult.items():
        for _ in range(k):
            np_=[0]*(len(p)+1)
            for i,c in enumerate(p):
                np_[i+1]=ADD[np_[i+1]][c]
                np_[i]=ADD[np_[i]][MUL[c][NEG[a]]]
            p=np_
    assert len(p)==17
    return p[8]==0
# directions of lines u x + v y = k : normalised (u,v): (1,t) t in F, and (0,1)   (same indexing as the script)
dirs=[(1,t) for t in F]+[(0,1)]
def normd(u,v):
    if u: return (1,MUL[INV[u]][v])
    return (0,1)
DI={d:i for i,d in enumerate(dirs)}
def coordwrt(n0):
    # affine coordinate on PG(1,9) with n0 at infinity: write d = alpha*n0 + beta*b, coordinate alpha/beta
    u0,v0=n0; b=(0,1) if u0 else (1,0)
    det=ADD[MUL[u0][b[1]]][NEG[MUL[v0][b[0]]]]; assert det
    res={}
    for d in dirs:
        if d==n0: continue
        u,v=d
        # solve alpha*u0+beta*b0=u, alpha*v0+beta*b1=v (Cramer)
        alpha=MUL[ADD[MUL[u][b[1]]][NEG[MUL[v][b[0]]]]][INV[det]]
        beta=MUL[ADD[MUL[u0][v]][NEG[MUL[v0][u]]]][INV[det]]
        assert beta
        res[DI[d]]=MUL[alpha][INV[beta]]
    assert len(set(res.values()))==9
    return res
COORD=[coordwrt(d) for d in dirs]
def lac_wrt(w,i0):
    mult=collections.Counter()
    for i,c in COORD[i0].items():
        if w[i]: mult[c]+=w[i]
    return e8_zero(mult)
def in_fam(w):
    return any(x==0 for x in w) and all(lac_wrt(w,i0) for i0 in range(10) if w[i0]==0)
# PGammaL(2,9) on directions: (u,v) -> (u,v)M, optional frobenius
GRP=[]
for a,b,c,d in itertools.product(F,repeat=4):
    if ADD[MUL[a][d]][NEG[MUL[b][c]]]==0: continue
    for fr in (False,True):
        perm=[]
        for (u,v) in dirs:
            if fr: u,v=frob(u),frob(v)
            perm.append(DI[normd(ADD[MUL[u][a]][MUL[v][c]],ADD[MUL[u][b]][MUL[v][d]])])
        GRP.append(tuple(perm))
GRP=sorted(set(GRP)); print("PGammaL(2,9) on directions: order",len(GRP)); assert len(GRP)==1440
def act(g,w):
    y=[0]*10
    for i in range(10): y[g[i]]=w[i]
    return tuple(y)
cache=os.environ.get('FAMCACHE',os.path.join(tempfile.gettempdir(),'q9_pencil_family.pkl'))   # regenerated automatically if absent
if os.path.exists(cache):
    FAM,ORBS=pickle.load(open(cache,'rb'))
else:
    # all w with w[9]=0 (direction (0,1) zero), weights<=7 on the other 9, sum 16, lacunary wrt index 9
    base=[]
    def rec(i,left,cur):
        if i==9:
            if left==0: base.append(tuple(cur)+(0,))
            return
        for a in range(min(r,left)+1):
            cur.append(a); rec(i+1,left-a,cur); cur.pop()
    rec(0,m,[])
    print("weight vectors with a zero at (0,1):",len(base))
    P9=[w for w in base if lac_wrt(w,9)]
    print("lacunary wrt (0,1):",len(P9))
    F9=[w for w in P9 if in_fam(w)]
    print("lacunary wrt all zeros:",len(F9))
    FAM=set()
    for w in F9:
        for g in GRP: FAM.add(act(g,w))
    # invariance check: every element of the closure is in the family
    bad=[w for w in FAM if not in_fam(w)]
    print("closure size",len(FAM),"non-family elements in closure:",len(bad))
    seen=set(); ORBS=[]
    for w in FAM:
        if w in seen: continue
        orb={act(g,w) for g in GRP}; seen|=orb; ORBS.append((max(orb),len(orb)))
    ORBS.sort(reverse=True)
    pickle.dump((FAM,ORBS),open(cache,'wb'))
print("FAM size",len(FAM),"orbits",len(ORBS))
print("orbit sizes",[n for _,n in ORBS])
ORBIDX={}
for oi,(mx,n) in enumerate(ORBS):
    for g in GRP: ORBIDX[act(g,mx)]=oi
assert len(ORBIDX)==len(FAM)
if len(sys.argv)>1 and sys.argv[1]=='orbits':
    for oi,(mx,n) in enumerate(ORBS): print("ORB",oi,mx,n)
    sys.exit(0)
# ================= Part 2 =================
# input files: PROF (planar profile list) and CLS (ALLSAT solutions and class representatives)
pts=[(x,y) for x in F for y in F]; PI={p:i for i,p in enumerate(pts)}
def lv(di,p): u,v=dirs[di]; return ADD[MUL[u][p[0]]][MUL[v][p[1]]]
LINES=[[[i for i,p in enumerate(pts) if lv(di,p)==k] for k in F] for di in range(10)]
# profiles
def parts(n,mx,ml):
    if n==0: yield (); return
    if ml==0: return
    for a in range(min(n,mx),0,-1):
        for rest in parts(n-a,a,ml-1): yield (a,)+rest
base={13:[(3,3,3,3)],15:[(5,5,1,1,1,1),(5,2,2,2,2,1),(4,4,2,2,1,1)]}
base[16]=[(6,6,3),(6,2,2,2,1,1,1),(6,3,2,1,1,1,1),(4,3,3,2,1,1,1),(4,3,2,2,2,1,1),(5,4,4,1,1),(5,3,3,1,1,1,1),(4,4,2,2,1,1,1),(6,4,2,1,1,1),(5,2,2,2,2,2),(3,2,2,2,2,2,2),(3,3,3,3,2,1)]
# check the profile file
fileprof=collections.defaultdict(set)
for l in open(PROF):
    l=l.split('#')[0].strip()
    if l: s,pp=l.split(':'); fileprof[int(s)].add(tuple(sorted(map(int,pp.split()),reverse=True)))
for s in (13,15,16): assert fileprof[s]==set(base[s]),s
need17=set(parts(16,7,8)); print("partitions of 16, <=8 parts, max<=7:",len(need17),"missing from file:",len(need17-fileprof[17]))
assert set(fileprof)=={13,15,16,17}
def reach(p,b):
    if len(b)>len(p): return False
    bb=list(b)+[0]*(len(p)-len(b)); return all(x>=y for x,y in zip(p,bb))
BAERL=set()
for g in GRP:
    BAERL.add(frozenset(g[DI[d]] for d in [(1,0),(1,1),(1,2),(0,1)]))
print("Baer sublines:",len(BAERL)); assert len(BAERL)==30
def check(w81,CASE,verbose=False):
    mu={pts[i]:int(w81[i]) for i in range(81) if w81[i]}
    if sum(mu.values())!=m: return 'sum'
    if sum(k-1 for k in mu.values())>1: return 'E'
    W=[[sum(int(w81[i]) for i in LINES[di][k]) for k in F] for di in range(10)]
    if max(max(x) for x in W)>r: return 'A'
    for di in range(10):
        if not any(x==0 for x in W[di]): return 'B'
        if not e8_zero(collections.Counter({k:W[di][k] for k in F if W[di][k]})): return 'O'
    Ys=[pts[i] for i in range(81) if w81[i]>=2]
    T=[]
    for i,p in enumerate(pts):
        if w81[i]: continue
        pen=tuple(W[di][lv(di,p)] for di in range(10))
        if 0 in pen: T.append((p,pen))
    for p,pen in T:
        if pen not in FAM: return 'F'
        if CASE is not None and ORBIDX[pen]<CASE: return "R"
    o=[pen for p,pen in T if p==(0,0)]
    if CASE is not None and (not o or o[0]!=ORBS[CASE][0]): return "norm"
    def okZ(pen,tc):
        prof=tuple(sorted([x for x in pen if x],reverse=True))
        for s,bl in base.items():
            e=17-s
            if tc>e: continue
            for b in bl:
                if reach(prof,b):
                    if s==13 and not any(all(pen[d]>=3 for d in sub) for sub in BAERL): continue
                    return True
        return tc==0      # s=17: every profile allowed, e=0
    tracechoices=[None] if not Ys else [(Ys[0],di) for di in range(10)]
    for tchoice in tracechoices:
        good=True
        for p,pen in T:
            tc=0
            if tchoice is not None:
                Y,di=tchoice
                if p!=Y and lv(di,p)==lv(di,Y): tc=1
            if not okZ(pen,tc): good=False; break
        if good: return 'OK'
    return 'PT'
# AGammaL(2,9) on points
Xs=np.array([p[0] for p in pts]); Ys_=np.array([p[1] for p in pts])
ADDn=np.array(ADD); MULn=np.array(MUL); FR=np.array([frob(a) for a in F])
perms=[]
for fr in (False,True):
    xs=FR[Xs] if fr else Xs; ys=FR[Ys_] if fr else Ys_
    for a,b,c,d in itertools.product(F,repeat=4):
        if ADD[MUL[a][d]][NEG[MUL[b][c]]]==0: continue
        x1=ADDn[MULn[a][xs],MULn[b][ys]]; y1=ADDn[MULn[c][xs],MULn[d][ys]]
        for e in F:
            for f in F:
                perms.append(ADDn[x1,e]*9+ADDn[y1,f])
perms=np.array(perms,dtype=np.int16); print("AGammaL(2,9) order",len(perms))
assert len({tuple(p) for p in perms[::997]})==len(perms[::997])
rows=np.arange(len(perms))[:,None]
def images(w):
    img=np.zeros((len(perms),81),dtype=np.int8); img[rows,perms]=w[None,:]; return img
def vec(mu):
    w=np.zeros(81,dtype=np.int8)
    for (x,y),k in mu: w[PI[(x,y)]]=k
    return w
penmask=np.zeros((81,10),dtype=np.int16)
for di in range(10):
    for i in LINES[di][0]: penmask[i,di]=1
assert all(lv(di,(0,0))==0 for di in range(10))
def canon(w):
    img=images(w); order=np.lexsort(img.T[::-1]); return tuple(img[order[-1]].tolist())
if len(sys.argv)>1 and sys.argv[1]=="perturb": exec(open(os.path.join(HERE,"perturb_part.py")).read()); sys.exit(0)
if len(sys.argv)>1 and sys.argv[1]=="assume": exec(open(os.path.join(HERE,"assume_part.py")).read()); sys.exit(0)
cases={20:['classA','classB'],56:['class1','class2','class3','class4','class5'],71:['class1','class2']}
for CASE,cls in cases.items():
    sols=set()
    for l in open(CLS+f'case{CASE}_all.txt'):
        if l.strip(): sols.add(tuple(vec(ast.literal_eval(l)).tolist()))
    res=collections.Counter(check(np.array(s),CASE) for s in sols)
    print(f"case {CASE}: {len(sols)} ALLSAT solutions; independent checker: {dict(res)}")
    w0=np.array(ORBS[CASE][0])
    norm=set(); fails=collections.Counter(); canons=set()
    for c in cls:
        mu=ast.literal_eval(open(CLS+f'case{CASE}_{c}.txt').read().strip().splitlines()[0])
        w=vec(mu); img=images(w)
        canons.add(tuple(img[np.lexsort(img.T[::-1])[-1]].tolist()))
        sel=(img[:,0]==0)&((img.astype(np.int16)@penmask)==w0[None,:]).all(axis=1)
        cand={tuple(x.tolist()) for x in img[sel]}
        ok={x for x in cand if check(np.array(x),CASE)=='OK'}
        for x in cand-ok: fails[check(np.array(x),CASE)]+=1
        print(f"  {c}: stabiliser {int((img==img[np.lexsort(img.T[::-1])[-1]]).all(axis=1).sum())}, normalised images {len(cand)}, accepted by checker {len(ok)}, rejected {len(cand)-len(ok)}")
        assert not (ok & norm); norm|=ok
    print(f"  classes pairwise inequivalent: {len(canons)==len(cls)}; union of accepted normalised images == ALLSAT set: {norm==sols}; rejected reasons {dict(fails)}")
    sc={}
    for s in sols:
        cf=canon(np.array(s,dtype=np.int8)); sc[cf]=sc.get(cf,0)+1
    print(f"  my canonisation of the ALLSAT set: {len(sc)} classes, sizes {sorted(sc.values())}, all equal to class-file reps: {set(sc)==canons}")
