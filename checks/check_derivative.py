#!/usr/bin/env python3
# check_derivative.py -- numerical test of Lemma 4.3 of the companion paper (vanishing of the pencil coefficients)
# on planar weight functions (solutions of the planar model PM(q,m): conditions (O),(F)).
#   H(lam) = prod_P <lam,P>^{n(P)},  P=(1,x,y);   coefficient c_j(v,lam) = [z^j] H(lam + z v).
# "Theorem 1" (= Lemma 4.3):   v free (H(v)!=0)  =>  c_j(v,lam)=0 for all rational lam, k<j<q.
# "Prop. 3" (auxiliary, stronger, not used in the paper): v any rational line, b(v) = number of closed empty points on v
#              =>  c_j(v,lam)=0 for all rational lam and max(k+1,k+b(v)) <= j <= q-1.
# usage: check_derivative.py q  "{(x,y):n,...}"      (q in {5,7,9,11,13}; GF(9) coded as a0+3*a1, i^2=-1)
import sys, itertools
q=int(sys.argv[1]); mu=eval(sys.argv[2]); m=sum(mu.values()); k=m-q
if q==9:
    def A(a,b): return (a%3+b%3)%3+3*((a//3+b//3)%3)
    def M(a,b):
        a0,a1,b0,b1=a%3,a//3,b%3,b//3
        return ((a0*b0-a1*b1)%3)+3*((a0*b1+a1*b0)%3)
else:
    def A(a,b): return (a+b)%q
    def M(a,b): return (a*b)%q
add=[[A(a,b) for b in range(q)] for a in range(q)]; mul=[[M(a,b) for b in range(q)] for a in range(q)]
def ev(l,P): return add[add[mul[l[0]][P[0]]][mul[l[1]][P[1]]]][mul[l[2]][P[2]]]
pts=[(1,x,y) for (x,y) in mu]; wts=[mu[(x,y)] for (x,y) in mu]
def proj():
    for a in range(q):
        for b in range(q): yield (1,a,b)
    for b in range(q): yield (0,1,b)
    yield (0,0,1)
PL=list(proj())                       # projective points = projective lines (same coordinates)
def weight(l): return sum(w for P,w in zip(pts,wts) if ev(l,P)==0)
W={l:weight(l) for l in PL}
free=[l for l in PL if W[l]==0]; assert (1,0,0) in free
nZ={Z:0 for Z in PL}
for P,w in zip(pts,wts): nZ[P]=w
def on(l,Z): return ev(l,Z)==0
openp={Z for Z in PL if any(on(l,Z) for l in free)}
closed_empty=[Z for Z in PL if nZ[Z]==0 and Z not in openp]
print(f"q={q} m={m} k={k}: free lines {len(free)} (incl. L), open points {len(openp)}, closed empty points {len(closed_empty)}, occupied points {len(pts)}")
def coeffs(v,lam):
    f=[1]
    for P,w in zip(pts,wts):
        a=ev(lam,P); b=ev(v,P)
        for _ in range(w):
            g=[0]*(len(f)+1)
            for i,c in enumerate(f):
                g[i]=add[g[i]][mul[c][a]]; g[i+1]=add[g[i+1]][mul[c][b]]
            f=g
    return f
allvec=[l for l in itertools.product(range(q),repeat=3) if any(l)]
bad1=bad3=0; stat={}
for v in PL:
    b=sum(1 for Z in closed_empty if on(v,Z))
    jmin=max(k+1,k+b)
    nonzero=set()
    for lam in allvec:
        c=coeffs(v,lam)
        for j in range(k+1,q):
            if c[j]!=0: nonzero.add(j)
    viol=[j for j in nonzero if j>=jmin]
    if W[v]==0 and nonzero: bad1+=1
    if viol: bad3+=1
    key=(W[v],b,tuple(sorted(nonzero)))
    stat[key]=stat.get(key,0)+1
print("Theorem 1 violations (free v):",bad1,"   Proposition 3 violations:",bad3)
print("(weight of v, b(v), set of j in (k,q) with c_j(v,.) not identically 0 on rational points) : number of lines")
for key in sorted(stat): print("  ",key,":",stat[key])
