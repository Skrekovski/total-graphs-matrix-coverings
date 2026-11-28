#!/usr/bin/env python3
# planar_bruteforce_gf.py -- exhaustive test of the planar bound (Proposition 4.5 of the companion paper), any small field (q = 3, 4, 5, ...).
# Formulation used here (Hasse-coefficient form, different from planar_bruteforce.c):
#   H(lam) = prod_P <lam,P>^{n(P)},  P = (1,x,y).   A line v is free if H(v) != 0  (L = (1,0,0) is free).
#   (O)+(F)  <=>  for every free line v and every line mu != v:  [s^j] H(mu + s v) = 0 for k < j < q.
# For every weight function n of total weight m = q+k satisfying this, the script records N = number of points of positive
# weight, whether all line weights are <= k, and whether H lies in the ideal (lam_0^q, lam_1^q, lam_2^q).
# Planar Theorem:  k < q - q/p  ==>  H in the ideal and N <= k+1.
# usage: planar_bruteforce_gf.py q m
import sys, itertools
q=int(sys.argv[1]); m=int(sys.argv[2]); k=m-q
if q==4:
    ADD=lambda a,b: a^b
    MT=[[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]]; MUL=lambda a,b: MT[a][b]; pchar=2
elif q==9:
    ADD=lambda a,b: (a%3+b%3)%3+3*((a//3+b//3)%3)
    def MUL(a,b):
        a0,a1,b0,b1=a%3,a//3,b%3,b//3
        return ((a0*b0-a1*b1)%3)+3*((a0*b1+a1*b0)%3)
    pchar=3
else:
    ADD=lambda a,b:(a+b)%q; MUL=lambda a,b:(a*b)%q; pchar=q
add=[[ADD(a,b) for b in range(q)] for a in range(q)]; mul=[[MUL(a,b) for b in range(q)] for a in range(q)]
P3=[(1,a,b) for a in range(q) for b in range(q)]+[(0,1,b) for b in range(q)]+[(0,0,1)]
aff=[(1,x,y) for x in range(q) for y in range(q)]
def ev(l,P): return add[add[mul[l[0]][P[0]]][mul[l[1]][P[1]]]][mul[l[2]][P[2]]]
EV=[[ev(l,P) for P in aff] for l in P3]
LINEPTS=[[i for i in range(len(aff)) if EV[li][i]==0] for li in range(len(P3))]
def polymul_lin(f,a,b):         # f * (a + b s)
    g=[0]*(len(f)+1)
    for i,c in enumerate(f):
        if c:
            g[i]=add[g[i]][mul[c][a]]; g[i+1]=add[g[i+1]][mul[c][b]]
    return g
def check(n):
    supp=[i for i in range(len(aff)) if n[i]]
    W=[sum(n[i] for i in LINEPTS[li]) for li in range(len(P3))]
    free=[li for li in range(len(P3)) if W[li]==0]
    for vi in free:               # L = P3[0] = (1,0,0) comes first
        for mi in range(len(P3)):
            if mi==vi: continue
            f=[1]
            for i in supp:
                a=EV[mi][i]; b=EV[vi][i]
                for _ in range(n[i]): f=polymul_lin(f,a,b)
            for j in range(k+1,q):
                if f[j]: return None
    return W
def in_frobenius_ideal(n):
    # expand H as a polynomial in lam_0,lam_1,lam_2 and test that every monomial has an exponent >= q
    H={(0,0,0):1}
    for i in range(len(aff)):
        for _ in range(n[i]):
            G={}
            for (e,c) in H.items():
                for t in range(3):
                    cc=mul[c][aff[i][t]]
                    if cc:
                        e2=list(e); e2[t]+=1; e2=tuple(e2); G[e2]=add[G.get(e2,0)][cc]
            H={e:c for e,c in G.items() if c}
    return all(max(e)>=q for e in H)
hist={}; nsol=0; bad=0; notideal=0
def rec(i,left,n):
    global nsol,bad,notideal
    if i==len(aff)-1:
        n[i]=left
        W=check(n)
        if W is not None:
            nsol+=1; N=sum(1 for x in n if x); A=max(W)<=k; I=in_frobenius_ideal(n)
            hist[(N,A,I)]=hist.get((N,A,I),0)+1
            if k<q-q//pchar and (N>k+1 or not I):
                bad+=1; print("COUNTEREXAMPLE",{aff[j][1:]:n[j] for j in range(len(aff)) if n[j]})
        n[i]=0; return
    for a in range(left+1):
        n[i]=a; rec(i+1,left-a,n)
    n[i]=0
rec(0,m,[0]*len(aff))
print(f"q={q} m={m} k={k} (theorem applies: {k<q-q//pchar}): solutions of (O)+(F): {nsol}; counterexamples: {bad}")
for key in sorted(hist): print(f"   N={key[0]}  all line weights<=k: {key[1]}  H in (lam_i^q): {key[2]}  : {hist[key]} solutions")
