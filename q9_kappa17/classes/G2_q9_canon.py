#!/usr/bin/env python3
# G2_q9_canon.py -- reduce a list of weight functions on AG(2,q) modulo AGammaL(2,q) (brute force over the whole group).
# usage: G2_q9_canon.py q infile1 [infile2 ...] > outfile     (one representative per class; statistics on stderr)
import sys, ast
import numpy as np
q=int(sys.argv[1])
if q==9:
    def A(a,b): return (a%3+b%3)%3+3*((a//3+b//3)%3)
    def M(a,b):
        a0,a1,b0,b1=a%3,a//3,b%3,b//3
        return ((a0*b0-a1*b1)%3)+3*((a0*b1+a1*b0)%3)
elif q==4:
    def A(a,b): return a^b
    def M(a,b): return [[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]][a][b]
else:
    def A(a,b): return (a+b)%q
    def M(a,b): return (a*b)%q
add=np.array([[A(a,b) for b in range(q)] for a in range(q)]); mul=np.array([[M(a,b) for b in range(q)] for a in range(q)])
frob=[np.arange(q)]
if q==9: frob.append(np.array([M(M(a,a),a) for a in range(q)]))
if q==4: frob.append(np.array([M(a,a) for a in range(q)]))
# all group elements as permutations of the q^2 points (index x*q+y):  (x,y) -> (a x^s + b y^s + e, c x^s + d y^s + f)
perms=[]
X=np.repeat(np.arange(q),q); Y=np.tile(np.arange(q),q)
for fr in frob:
    xs=fr[X]; ys=fr[Y]
    for a in range(q):
        for b in range(q):
            for c in range(q):
                for d in range(q):
                    if A(M(a,d),[t for t in range(q) if A(M(b,c),t)==0][0])==0: continue
                    x1=add[mul[a][xs],mul[b][ys]]; y1=add[mul[c][xs],mul[d][ys]]
                    for e in range(q):
                        for f in range(q):
                            perms.append(add[x1,e]*q+add[y1,f])
perms=np.array(perms,dtype=np.int16)
sys.stderr.write(f"group order {len(perms)}\n")
def canon(mu):
    w=np.zeros(q*q,dtype=np.int8)
    for (x,y),k in mu: w[x*q+y]=k
    img=np.zeros((len(perms),q*q),dtype=np.int8)
    rows=np.arange(len(perms))[:,None]
    img[rows,perms]=w[None,:]
    # lexicographically largest image
    order=np.lexsort(img.T[::-1])
    best=img[order[-1]]
    stab=int((img==best).all(axis=1).sum())
    return tuple(int(v) for v in best),stab
seen={}; n=0
for fn in sys.argv[2:]:
    for line in open(fn):
        if not line.strip(): continue
        mu=ast.literal_eval(line); n+=1
        c,stab=canon(mu)
        if c not in seen: seen[c]=[0,stab]
        seen[c][0]+=1
for c,(cnt,stab) in seen.items():
    print([((i//q,i%q),c[i]) for i in range(q*q) if c[i]])
    sys.stderr.write(f"class: {cnt} solutions, stabiliser order {stab}\n")
sys.stderr.write(f"{n} solutions, {len(seen)} classes modulo AGammaL(2,{q})\n")
