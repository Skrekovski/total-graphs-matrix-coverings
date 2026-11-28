#!/usr/bin/env python3
# xb_monomials.py -- expands the Redei form H of the Baer multiset X_B (q=9, m=15, k=6) and lists the
# "interior" monomials (all exponents <= 8) together with their base-3 digit sums (B_0,B_1).
# Expected (remark after Corollary 4.7 of the companion paper): H is not in (lam_i^9), and every interior monomial has (B_0,B_1) = (0,5).
def A(a,b): return (a%3+b%3)%3+3*((a//3+b//3)%3)
def M(a,b):
    a0,a1,b0,b1=a%3,a//3,b%3,b//3
    return ((a0*b0-a1*b1)%3)+3*((a0*b1+a1*b0)%3)
inv={a:[b for b in range(9) if M(a,b)==1][0] for a in range(1,9)}
w=3; pts=[]
for a in range(3):
    for b in range(3):
        d=inv[A(a,w)]; pts.append((1,d,M(b,d)))
for t in range(3,9): pts.append((1,0,t))
H={(0,0,0):1}
for P in pts:
    G={}
    for e,c in H.items():
        for t in range(3):
            cc=M(c,P[t])
            if cc:
                e2=list(e); e2[t]+=1; e2=tuple(e2); G[e2]=A(G.get(e2,0),cc)
    H={e:c for e,c in G.items() if c}
interior=[e for e in H if max(e)<=8]
print("monomials of H:",len(H),"  interior (all exponents <= 8):",len(interior))
ds=set()
for e in interior:
    B0=sum(x%3 for x in e); B1=sum((x//3)%3 for x in e); ds.add((B0,B1))
print("digit sums (B_0,B_1) of the interior monomials:",sorted(ds))
print("sample interior monomials:",sorted(interior)[:8])
