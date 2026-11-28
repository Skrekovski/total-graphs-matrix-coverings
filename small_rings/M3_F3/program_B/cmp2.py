import itertools,subprocess,os,sys
M=[(a,b,c,d) for a in range(3) for b in range(3) for c in range(3) for d in range(3)]
det=lambda x:(x[0]*x[3]-x[1]*x[2])%3
sub=lambda x,y:tuple((i-j)%3 for i,j in zip(x,y))
def rank(x): return 0 if x==(0,0,0,0) else (1 if det(x)==0 else 2)
ix={x:i for i,x in enumerate(M)}  # index = a*27+b*9+c*3+d  matches pw
cov=[sum(1<<j for j,X in enumerate(M) if det(tuple((a+b)%3 for a,b in zip(X,d)))==0) for d in M]
full=(1<<81)-1
for m in (4,5):
 for R in (1,2):
  A=ix[(1,0,0,0) if R==1 else (1,0,0,1)]
  bf=set()
  for c in itertools.combinations([i for i in range(1,81) if i!=A],m-2):
    S=(0,A)+c
    if max(rank(sub(M[a],M[b])) for a in S for b in S)!=R: pass
    if any(rank(sub(M[a],M[b]))>R for a in S for b in S): continue
    s=0
    for i in S: s|=cov[i]
    if s==full: bf.add(frozenset(S))
  for env in ({"NOSYM":"1"},{"NOSYM":"1","NOEXCL":"1"}):
    out=subprocess.run(["./chk4","2",str(m),str(R),"50"],capture_output=True,text=True,env=dict(os.environ,DUMP="1",**env)).stdout
    fs=set(frozenset(map(int,l.split()[1:])) for l in out.splitlines() if l.startswith("SET"))
    fsd=set(f for f in fs if len(f)==m)
    print(m,R,env,"bf",len(bf),"search distinct",len(fsd),"missing",len(bf-fsd),"extra-invalid",len([f for f in fs if (lambda s:s!=full)(sum(cov[i] for i in f) and eval('|'.join(str(cov[i]) for i in f)))]))
