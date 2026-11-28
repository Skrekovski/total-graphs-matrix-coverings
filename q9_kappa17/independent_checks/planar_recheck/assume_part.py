import random, subprocess, time
random.seed(7)
CASE=int(sys.argv[2]); OPTS=sys.argv[3].split(',')
def check_opt(w81,CASE,opt):
    mu={pts[i]:int(w81[i]) for i in range(81) if w81[i]}
    if sum(mu.values())!=m or max(mu.values())>4: return 'sum'
    if sum(k-1 for k in mu.values())>1: return 'E'
    W=[[sum(int(w81[i]) for i in LINES[di][k]) for k in F] for di in range(10)]
    if max(max(x) for x in W)>r: return 'A'
    for di in range(10):
        if not any(x==0 for x in W[di]): return 'B'
        if 'O' in opt and not e8_zero(collections.Counter({k:W[di][k] for k in F if W[di][k]})): return 'O'
    if w81[0]: return 'norm'
    if tuple(W[di][0] for di in range(10))!=ORBS[CASE][0]: return 'norm'
    Ys=[pts[i] for i in range(81) if w81[i]>=2]
    T=[]
    for i,p in enumerate(pts):
        if w81[i]: continue
        pen=tuple(W[di][lv(di,p)] for di in range(10))
        if 0 in pen: T.append((p,pen))
    for p,pen in T:
        if pen not in FAM: return 'F'
        if 'R' in opt and ORBIDX[pen]<CASE: return 'R'
    if 'P' not in opt: return 'OK'
    def okZ(pen,tc):
        prof=tuple(sorted([x for x in pen if x],reverse=True))
        if len(prof)>8: return False
        for s,bl in base.items():
            e=17-s
            if 'T' in opt and tc>e: continue
            for b in bl:
                if reach(prof,b):
                    if 'S' in opt and s==13 and not any(all(pen[d]>=3 for d in sub) for sub in BAERL): continue
                    return True
        return tc==0 or 'T' not in opt
    tracechoices=[None] if (not Ys or 'T' not in opt) else [(Ys[0],di) for di in range(10)]
    for tchoice in tracechoices:
        good=True
        for p,pen in T:
            tc=0
            if tchoice is not None:
                Y,di=tchoice
                if p!=Y and lv(di,p)==lv(di,Y): tc=1
            if not okZ(pen,tc): good=False; break
        if good: return 'OK'
    return 'P/T/S'
# test configurations: moves of units along lines through the origin (keep the origin pencil), from the ALLSAT solutions of all three cases
sols=[]
for c in (20,56,71):
    for l in open(CLS+f'case{c}_all.txt'):
        if l.strip(): sols.append(vec(ast.literal_eval(l)))
w0=ORBS[CASE][0]
own=[s for s in sols if tuple(int(x) for x in (s.astype(np.int16)@penmask))==w0 and s[0]==0]
print("ALLSAT solutions with this origin pencil:",len(own))
tests=set(tuple(s.tolist()) for s in own)
lineof={}
for i,p in enumerate(pts):
    if i: lineof[i]=[j for j,p2 in enumerate(pts) if j and j!=i and any(lv(di,p)==0 and lv(di,p2)==0 for di in range(10))]
pool=[s.copy() for s in own]
while len(tests)<int(sys.argv[4]):
    w=random.choice(pool).copy()
    for _ in range(random.choice([1,1,2,2,3])):
        sup=[i for i in range(1,81) if w[i]]; i=random.choice(sup)
        if random.random()<0.6: j=random.choice(lineof[i])
        else:
            # pair move off the origin lines: move a unit from i to j and from j' to i' along a common line pattern
            j=random.randrange(1,81)
            if any(lv(di,pts[j])==0 for di in range(10)) != any(lv(di,pts[i])==0 for di in range(10)): continue
            if not all((lv(di,pts[i])==0)==(lv(di,pts[j])==0) for di in range(10)): continue
        w[i]-=1; w[j]+=1
    if max(w)>4: continue
    tests.add(tuple(w.tolist()))
tests=sorted(tests)
tf=f'tests_case{CASE}.txt'
with open(tf,'w') as f:
    for t in tests: f.write(repr(sorted((pts[i],t[i]) for i in range(81) if t[i]))+'\n')
for opt in OPTS:
    mine=[check_opt(np.array(t),CASE,opt) for t in tests]
    env=dict(os.environ); env.update(CASE=str(CASE),EMAX='1',TESTFILE=tf,TESTOUT=f'res_{CASE}_{opt}.txt')
    t0=time.time()
    subprocess.run([sys.executable,os.path.join(HERE,'planar_assume.py'),'9','16',PROF,opt,'-1','cadical153','4'],env=env,capture_output=True)
    theirs=[l.strip() for l in open(f'res_{CASE}_{opt}.txt')]
    agree=sum(1 for a,b in zip(mine,theirs) if (a=='OK')==(b=='SAT'))
    dis=[(a,b) for a,b in zip(mine,theirs) if (a=='OK')!=(b=='SAT')]
    print(f"case {CASE} opt {opt}: {len(tests)} configs, checker {dict(collections.Counter(mine))}, script {dict(collections.Counter(theirs))}, agree {agree}/{len(theirs)}, disagreements {collections.Counter(dis)} ({time.time()-t0:.0f}s)",flush=True)
