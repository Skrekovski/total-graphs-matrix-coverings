# Independent brute force of PM(4,6) constraints, compared with ALLSAT of G2_q9_planar_sat.py
import itertools, collections, sys, subprocess, os, ast
q=4; m=6; r=2
M4=[[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]]
def add(a,b): return a^b
def mul(a,b): return M4[a][b]
inv=[None,1,3,2]
F=range(4)
pts=[(x,y) for x in F for y in F]
dirs=[(1,t) for t in F]+[(0,1)]; DI={d:i for i,d in enumerate(dirs)}
def lv(di,p): u,v=dirs[di]; return add(mul(u,p[0]),mul(v,p[1]))
def lac(mult):   # prod (z+a)^k, coefficients z^j for j=m-q+1..q-1 vanish
    p=[1]
    for a,k in mult.items():
        for _ in range(k):
            n=[0]*(len(p)+1)
            for i,c in enumerate(p): n[i+1]^=c; n[i]^=mul(c,a)
            p=n
    return all(p[j]==0 for j in range(m-q+1,q))
def normd(u,v): return (1,mul(inv[u],v)) if u else (0,1)
def coord(n0):
    u0,v0=n0; b=(0,1) if u0 else (1,0); det=add(mul(u0,b[1]),mul(v0,b[0]))
    res={}
    for d in dirs:
        if d==n0: continue
        u,v=d; al=mul(add(mul(u,b[1]),mul(v,b[0])),inv[det]); be=mul(add(mul(u0,v),mul(v0,u)),inv[det]); res[DI[d]]=mul(al,inv[be])
    return res
CO=[coord(d) for d in dirs]
def infam(pen): return 0 in pen and all(lac(collections.Counter({CO[i0][i]:pen[i] for i in CO[i0] if pen[i]})) for i0 in range(5) if pen[i0]==0)
GRP=set()
for a,b,c,d in itertools.product(F,repeat=4):
    if add(mul(a,d),mul(b,c))==0: continue
    GRP.add(tuple(DI[normd(add(mul(u,a),mul(v,c)),add(mul(u,b),mul(v,d)))] for (u,v) in dirs))
def act(g,w):
    y=[0]*5
    for i in range(5): y[g[i]]=w[i]
    return tuple(y)
FAM=[w for w in itertools.product(range(r+1),repeat=5) if sum(w)==m and infam(w)]
seen=set(); ORB=[]
for w in FAM:
    if w in seen: continue
    o={act(g,w) for g in GRP}; seen|=o; ORB.append(max(o))
ORB.sort(reverse=True); OI={}
for i,mx in enumerate(ORB):
    for g in GRP: OI[act(g,mx)]=i
print("q=4 pencil family",len(FAM),"PGL orbits",len(ORB),ORB)
PROF={(2,2,2)}   # s=7 Baer, e=0
def check(mu,opt,case):
    W=[[sum(mu.get(p,0) for p in pts if lv(di,p)==k) for k in F] for di in range(5)]
    if max(max(x) for x in W)>r: return False
    for di in range(5):
        if sum(1 for x in W[di] if x==0)<2*q-1-m: return False
        if 'O' in opt and not lac(collections.Counter({k:W[di][k] for k in F if W[di][k]})): return False
    for p in pts:
        if mu.get(p,0): continue
        pen=tuple(W[di][lv(di,p)] for di in range(5))
        if 0 not in pen: continue
        if 'F' in opt and not infam(pen): return False
        if 'F' in opt and case is not None and 'R' in opt and OI[pen]<case: return False
        if 'P' in opt and tuple(sorted([x for x in pen if x],reverse=True)) not in PROF: return False
    if case is None:
        if W[DI[(1,0)]][0] or W[DI[(0,1)]][0]: return False
    else:
        if mu.get((0,0),0): return False
        if tuple(W[di][0] for di in range(5))!=ORB[case]: return False
    return True
mumax=int(sys.argv[1])
allmu=[]
def rec(i,left,cur):
    if i==16:
        if left==0: allmu.append(dict(cur))
        return
    for k in range(0,min(mumax,left)+1):
        if k: cur[pts[i]]=k
        rec(i+1,left-k,cur)
        if k: del cur[pts[i]]
rec(0,m,{})
print("weight functions:",len(allmu))
HERE=os.path.dirname(os.path.abspath(__file__)); PY=sys.executable; SCR=os.path.join(HERE,'..','..','planar','G2_q9_planar_sat.py')
PF=os.path.join(HERE,'..','..','planar','profiles','G2_q9_profiles_q4.txt')
for opt in ['', 'O', 'F', 'OF', 'POF']:
    for case in ([None] if 'F' not in opt else [None]+list(range(len(ORB)))):
        mine={tuple(sorted(mu.items())) for mu in allmu if check(mu,opt+('R' if case is not None else ''),case)}
        env=dict(os.environ); env['ALLSAT']='out.txt'
        if case is not None: env['CASE']=str(case)
        o=opt+('R' if case is not None else '')
        subprocess.run([PY,SCR,'4','6',PF,o or 'A','-1','cadical153',str(mumax)],env=env,capture_output=True)
        theirs={tuple(sorted(ast.literal_eval(l))) for l in open('out.txt') if l.strip()}
        print(f"mumax={mumax} opt={o or '-'} case={case}: brute force {len(mine)}, script ALLSAT {len(theirs)}, equal={mine==theirs}",flush=True)
