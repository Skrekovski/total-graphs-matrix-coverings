# Independent brute force of PM(5,m) constraints (A),(B),(O),(F),(R)+normalisation, compared with ALLSAT of G2_q9_planar_sat.py
import itertools, collections, sys, subprocess, os, ast
q=5; m=int(sys.argv[1]); r=m-q; mumax=int(sys.argv[2])
F=range(q); inv=[None]+[pow(a,q-2,q) for a in range(1,q)]
pts=[(x,y) for x in F for y in F]; PI={p:i for i,p in enumerate(pts)}
dirs=[(1,t) for t in F]+[(0,1)]; DI={d:i for i,d in enumerate(dirs)}
def lv(di,p): u,v=dirs[di]; return (u*p[0]+v*p[1])%q
LN=[[[PI[p] for p in pts if lv(di,p)==k] for k in F] for di in range(q+1)]
PL=[[LN[di][lv(di,p)] for di in range(q+1)] for p in pts]
def lac(mult):
    p=[1]
    for a,k in mult.items():
        for _ in range(k):
            n=[0]*(len(p)+1)
            for i,c in enumerate(p): n[i+1]=(n[i+1]+c)%q; n[i]=(n[i]+c*a)%q
            p=n
    return all(p[j]==0 for j in range(m-q+1,q))
def normd(u,v): return (1,(inv[u]*v)%q) if u%q else (0,1)
def coord(n0):
    u0,v0=n0; res={}
    for d in dirs:
        if d==n0: continue
        u,v=d; den=(u0*v-v0*u)%q; res[DI[d]]=((u if u0 else v)*inv[den])%q   # Moebius: numerator linear form independent of den
    assert len(set(res.values()))==q
    return res
CO=[coord(d) for d in dirs]
def infam(pen): return 0 in pen and all(lac(collections.Counter({CO[i0][i]:pen[i] for i in CO[i0] if pen[i]})) for i0 in range(q+1) if pen[i0]==0)
GRP=set()
for a,b,c,d in itertools.product(F,repeat=4):
    if (a*d-b*c)%q==0: continue
    GRP.add(tuple(DI[normd((u*a+v*c)%q,(u*b+v*d)%q)] for (u,v) in dirs))
def act(g,w):
    y=[0]*(q+1)
    for i in range(q+1): y[g[i]]=w[i]
    return tuple(y)
FAM=[w for w in itertools.product(range(r+1),repeat=q+1) if sum(w)==m and infam(w)]
seen=set(); ORB=[]
for w in FAM:
    if w in seen: continue
    o={act(g,w) for g in GRP}; seen|=o; ORB.append(max(o))
ORB.sort(reverse=True); OI={}
for i,mx in enumerate(ORB):
    for g in GRP: OI[act(g,mx)]=i
print(f"q=5 m={m}: pencil family {len(FAM)}, PGL orbits {len(ORB)}",flush=True)
def check(w,opt,case):
    W=[[sum(w[i] for i in LN[di][k]) for k in F] for di in range(q+1)]
    if max(max(x) for x in W)>r: return False
    for di in range(q+1):
        if sum(1 for x in W[di] if x==0)<2*q-1-m: return False
        if 'O' in opt and not lac(collections.Counter({k:W[di][k] for k in F if W[di][k]})): return False
    for i,p in enumerate(pts):
        if w[i]: continue
        pen=tuple(W[di][lv(di,p)] for di in range(q+1))
        if 0 not in pen: continue
        if 'F' in opt and not infam(pen): return False
        if case is not None and OI[pen]<case: return False
    if case is None:
        if W[DI[(1,0)]][0] or W[DI[(0,1)]][0]: return False
    else:
        if w[0]: return False
        if tuple(W[di][0] for di in range(q+1))!=ORB[case]: return False
    return True
def enum(allowed,origin_pen=None):
    out=[]; w=[0]*25; lw=[[0]*q for _ in range(q+1)]
    def rec(j,left):
        if left==0: out.append(tuple(w)); return
        if j==len(allowed): return
        i=allowed[j]; p=pts[i]
        for k in range(0,min(mumax,left)+1):
            if k:
                ok=all(lw[di][lv(di,p)]+k<=r for di in range(q+1))
                if origin_pen is not None: ok=ok and all(lw[di][0]+k<=origin_pen[di] for di in range(q+1) if lv(di,p)==0)
                if not ok: break
                for di in range(q+1): lw[di][lv(di,p)]+=k
                w[i]=k
            rec(j+1,left-k)
            if k:
                for di in range(q+1): lw[di][lv(di,p)]-=k
                w[i]=0
    rec(0,m); return out
HERE=os.path.dirname(os.path.abspath(__file__)); PY=sys.executable; SCR=os.path.join(HERE,'..','..','planar','G2_q9_planar_sat.py')
PF=os.path.join(HERE,'..','..','planar','profiles','G2_q9_profiles_q5.txt')
def run(o,case):
    env=dict(os.environ); env['ALLSAT']='out5.txt'
    if case is not None: env['CASE']=str(case)
    subprocess.run([PY,SCR,'5',str(m),PF,o or 'A','-1','cadical153',str(mumax)],env=env,capture_output=True)
    return {tuple(sorted(ast.literal_eval(l))) for l in open('out5.txt') if l.strip()}
def asmu(w): return tuple(sorted((pts[i],w[i]) for i in range(25) if w[i]))
base=enum([i for i,p in enumerate(pts) if p[0]!=0 and p[1]!=0])
print("candidates (x=0,y=0 free):",len(base),flush=True)
for opt in sys.argv[3].split(','):
    o=opt.replace('-','')
    mine={asmu(w) for w in base if check(w,o,None)}
    th=run(o,None); print(f"m={m} mumax={mumax} opt={opt} no case: brute force {len(mine)}, script {len(th)}, equal={mine==th}",flush=True)
if len(sys.argv)>4:
    for case in range(len(ORB)):
        cand=enum([i for i in range(1,25)],ORB[case])
        for opt in sys.argv[4].split(','):
            mine={asmu(w) for w in cand if check(w,opt,case)}
            th=run(opt+'R',case); print(f"m={m} mumax={mumax} opt={opt}R case={case}: brute force {len(mine)}, script {len(th)}, equal={mine==th}",flush=True)
