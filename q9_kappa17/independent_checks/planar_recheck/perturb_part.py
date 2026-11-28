import random
random.seed(1)
allsols=[]
for CASE in (20,56,71):
    for l in open(CLS+f'case{CASE}_all.txt'):
        if l.strip(): allsols.append(vec(ast.literal_eval(l)))
classcanon=set()
for CASE,cls in {20:['classA','classB'],56:['class1','class2','class3','class4','class5'],71:['class1','class2']}.items():
    for c in cls: classcanon.add(canon(vec(ast.literal_eval(open(CLS+f'case{CASE}_{c}.txt').read().strip()))))
seen=set(); stats=collections.Counter(); newfound=[]
def test(w):
    t=tuple(w.tolist())
    if t in seen: return
    seen.add(t)
    res=check(w,None); stats[res]+=1
    if res=='OK':
        if canon(w) not in classcanon: newfound.append(t); print("NEW ACCEPTED CONFIG (not in 9 classes):",t,flush=True)
for w in allsols:
    sup=[i for i in range(81) if w[i]]
    for i in sup:
        for j in range(81):
            if j==i: continue
            w2=w.copy(); w2[i]-=1; w2[j]+=1; test(w2)
print("1-moves:",dict(stats),flush=True)
for w in allsols:
    sup=[i for i in range(81) if w[i]]
    for _ in range(3000):
        w2=w.copy()
        for _ in range(2):
            s2=[i for i in range(81) if w2[i]]; i=random.choice(s2); j=random.randrange(81); w2[i]-=1; w2[j]+=1
        test(w2)
print("1+2-moves total:",dict(stats),"new accepted configs:",len(newfound),flush=True)
