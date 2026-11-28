#!/usr/bin/env python3
# G2_q9_lift_sat.py -- exact lifting step: is there a covering D of M_2(F_q), |D|=m, whose multiset of first columns
# {d e_1 : d in D} is a GIVEN multiset X_1 of AG(2,q)?   (D covering: for every x there is d in D with det(x-d)=0.)
# Unknowns: the second columns b_i of the m matrices d_i=(a_i|b_i), a_i in X_1 given.  y[i][b] <-> b_i=b,
# z[i][phi][c] <-> phi.b_i=c (phi runs over the q+1 row directions).
#  (C) covering, exact:  for every x=(x1|x2):  some i with a_i=x1, or some i with (x2-b_i) parallel to (x1-a_i), i.e.
#      z[i][phi][phi.x2] for phi orthogonal to x1-a_i.
#  symmetry (d -> dQ+T with Q=[[1,s],[0,t]], T=(0|b0) fixes all first columns):  b_1=0 and b_2 in {0,e}, where a_2 != a_1 and e is a
#      fixed vector not parallel to a_2-a_1.
#  redundant constraints (valid for coverings with m<=2q-2; options):
#   A: #{i : phi d_i v = k} <= m-q for all phi,v,k (Theorem G);
#   P: profile condition (Lemma P) for the points of weight 0 in all planes rho_v and in all dual planes;
#   E: tight-line condition in the plane of first columns (see the comment in the code; valid for every covering);
#   O: for all phi,v the numbers w_k=#{i: phi d_i v=k} satisfy prod (z+k)^{w_k} = z^q A + B, deg B <= m-q (Corollary L).
# usage: G2_q9_lift_sat.py q m solutionsfile [options AO] [solver]     (one multiset per line: [((x,y),mu),...])
import sys, time, ast
from collections import Counter
from pysat.solvers import Solver
q=int(sys.argv[1]); m=int(sys.argv[2]); r=m-q
OPT=sys.argv[4] if len(sys.argv)>4 else 'AO'
SOLVER=sys.argv[5] if len(sys.argv)>5 else 'cadical153'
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
add=[[A(a,b) for b in range(q)] for a in range(q)]; mul=[[M(a,b) for b in range(q)] for a in range(q)]
neg=[[b for b in range(q) if add[a][b]==0][0] for a in range(q)]
inv=[0]+[[b for b in range(q) if mul[a][b]==1][0] for a in range(1,q)]
sub=lambda a,b: add[a][neg[b]]
vecs=[(x,y) for x in range(q) for y in range(q)]
dirs=[(1,t) for t in range(q)]+[(0,1)]
dot=lambda p,v: add[mul[p[0]][v[0]]][mul[p[1]][v[1]]]
def orth(u):       # index of the direction phi with phi.u=0, u != 0
    for i,p in enumerate(dirs):
        if dot(p,u)==0: return i
def pmul(f,k):
    g=[0]*(len(f)+1)
    for i,c in enumerate(f):
        g[i+1]=add[g[i+1]][c]; g[i]=add[g[i]][mul[c][k]]
    return g
PATT=[]
def rec(k,left,f,w):
    if k==q:
        if left==0 and all(f[d]==0 for d in range(m-q+1,q)): PATT.append(tuple(w))
        return
    for a in range(0,min(r,left)+1):
        g=f
        for _ in range(a): g=pmul(g,k)
        rec(k+1,left-a,g,w+[a])
if 'O' in OPT or 'P' in OPT: rec(0,m,[1],[])
def solve_instance(mu):
    a=[p for p,k in mu for _ in range(k)]; assert len(a)==m
    # members 0 and 1 must have different first columns
    j=[i for i in range(m) if a[i]!=a[0]][0]; a[1],a[j]=a[j],a[1]
    top=[0]; cl=[]
    def nv():
        top[0]+=1; return top[0]
    y=[[nv() for _ in vecs] for _ in range(m)]
    z=[[[nv() for c in range(q)] for _ in dirs] for _ in range(m)]
    for i in range(m):
        cl.append(list(y[i]))
        for pi,p in enumerate(dirs):
            cl.append(list(z[i][pi]))
            for c1 in range(q):
                for c2 in range(c1): cl.append([-z[i][pi][c1],-z[i][pi][c2]])
            for bi,b in enumerate(vecs): cl.append([-y[i][bi],z[i][pi][dot(p,b)]])
        # y determined by two z's:  z[i][phi0][c0] & z[i][phi1][c1] -> y[i][b]
        for bi,b in enumerate(vecs): cl.append([-z[i][0][dot(dirs[0],b)],-z[i][q][dot(dirs[q],b)],y[i][bi]])
    # (C)
    Aset=set(a); ncov=0
    for x1 in vecs:
        if x1 in Aset: continue
        for x2 in vecs:
            c=[]
            for i in range(m):
                pi=orth((sub(x1[0],a[i][0]),sub(x1[1],a[i][1])))
                c.append(z[i][pi][dot(dirs[pi],x2)])
            cl.append(c); ncov+=1
    # symmetry
    cl.append([y[0][vecs.index((0,0))]])
    u=(sub(a[1][0],a[0][0]),sub(a[1][1],a[0][1])); e=(1,0) if u[1] else (0,1)
    cl.append([y[1][vecs.index((0,0))],y[1][vecs.index(e)]])
    def counter(lits,kmax):
        prev=[True]+[False]*kmax
        for x in lits:
            if x is False: continue
            if x is True:
                prev=[True]+prev[:-1]; continue
            cur=[True]
            for j_ in range(1,kmax+1):
                aa=prev[j_]; bb=prev[j_-1]
                if bb is False: cur.append(aa); continue
                if aa is True: cur.append(True); continue
                v=nv()
                if bb is True:
                    if aa is False: cl.append([-v,x]); cl.append([v,-x])
                    else: cl.append([-v,aa,x]); cl.append([v,-aa]); cl.append([v,-x])
                else:
                    if aa is False: cl.append([-v,x]); cl.append([-v,bb]); cl.append([v,-x,-bb])
                    else: cl.append([-v,aa,x]); cl.append([-v,aa,bb]); cl.append([v,-aa]); cl.append([v,-x,-bb])
                cur.append(v)
            prev=cur
        return prev
    if 'A' in OPT or 'O' in OPT:
        if 'O' in OPT:
            memo={}; nodes=[]
            def build(level,sufs):
                key=(level,sufs)
                if key in memo: return memo[key]
                if level==q: memo[key]=-1; return -1
                ch={}
                for w0 in sorted(set(s_[0] for s_ in sufs)): ch[w0]=build(level+1,frozenset(s_[1:] for s_ in sufs if s_[0]==w0))
                nodes.append((level,ch)); memo[key]=len(nodes)-1; return len(nodes)-1
            root=build(0,frozenset(PATT))
        for pi,p in enumerate(dirs):
            pa=[dot(p,a[i]) for i in range(m)]
            for v in dirs:          # v=(v1,v2): phi d v = v1*(phi.a) + v2*(phi.b)
                if v[1]==0: continue        # plane of first columns: fixed data
                iv=inv[v[1]]
                W=[]
                for k in range(q):
                    lits=[z[i][pi][mul[sub(k,mul[v[0]][pa[i]])][iv]] for i in range(m)]
                    c=counter(lits,r+1)
                    if c[r+1] is not False: cl.append([-c[r+1]])        # (A)
                    W.append(c)
                if 'O' in OPT:
                    yv=[nv() for _ in nodes]; cl.append([yv[root]])
                    for nd,(level,ch) in enumerate(nodes):
                        c=W[level]
                        for w0 in range(0,r+1):
                            clause=[-yv[nd]]
                            if w0>=1: clause.append(-c[w0])
                            if c[w0+1] is not False: clause.append(c[w0+1])
                            if w0 in ch:
                                if ch[w0]==-1: continue
                                clause.append(yv[ch[w0]])
                            cl.append(clause)
    if 'E' in OPT:
        # (E) tight lines of the plane rho_1 (equality case of the proof of Theorem G; valid for EVERY covering):
        # let g={a: phi.a=k} be a line of rho_1 met by exactly m-q members and w a point of g of weight 0.  For s in F_q let
        # sigma_s={(v,x): phi.x = k v_1 + s v_2} (the planes through g other than rho_1); member i lies in sigma_s iff phi.a_i=k and
        # phi.b_i=s.  If sigma_s contains no member, the q lines through w in sigma_s other than g are skew to L, so each contains
        # a point c n sigma_s of a member c not meeting g; there are exactly q such members, so each line contains exactly one.
        # The line through w and the point of member i (phi.a_i != k) has the coordinate
        #     kappa_i = psi'_i . b_i + s c_i,   c_i = psi.(a_i-w)/(phi.a_i-k),  psi'_i = psi - c_i phi,   psi a fixed row with psi.a0=1, phi.a0=0.
        cnt_a=Counter(a)
        for pi,p in enumerate(dirs):
            a0=(neg[p[1]],p[0])                      # phi.a0=0
            psi=[pp for pp in dirs if dot(pp,a0)!=0][0]; ps_=inv[dot(psi,a0)]; psi=(mul[ps_][psi[0]],mul[ps_][psi[1]])
            for k in range(q):
                on=[i for i in range(m) if dot(p,a[i])==k]
                if len(on)!=m-q: continue
                off=[i for i in range(m) if dot(p,a[i])!=k]; assert len(off)==q
                for w in vecs:
                    if dot(p,w)!=k or w in cnt_a: continue
                    info=[]
                    for i in off:
                        ci=mul[dot(psi,(sub(a[i][0],w[0]),sub(a[i][1],w[1])))][inv[sub(dot(p,a[i]),k)]]
                        pp=(sub(psi[0],mul[ci][p[0]]),sub(psi[1],mul[ci][p[1]]))      # psi'_i  (non-zero: psi'_i.a0=1)
                        eta=pp[0] if pp[0] else pp[1]; ie=inv[eta]
                        di=dirs.index((mul[ie][pp[0]],mul[ie][pp[1]]))
                        info.append((i,ci,di,ie))
                    for s_ in range(q):
                        guard=[z[i][pi][s_] for i in on]
                        for kap in range(q):
                            lits=[z[i][di][mul[sub(kap,mul[s_][ci])][ie]] for (i,ci,di,ie) in info]
                            for x1 in range(len(lits)):
                                for x2 in range(x1): cl.append([-lits[x1],-lits[x2]]+guard)
                            cl.append(lits+guard)
    if 'P' in OPT:
        # profile condition (consequence of Lemma P / Corollary L) in the planes rho_v, v != e_1, and in the dual planes (rows phi):
        # a point Z of weight 0 on a line of weight 0 has a profile from the lacunary list
        plist=sorted(set(tuple(sorted([x for x in w if x],reverse=True)) for w in PATT))
        def profile_clause(occ,thr):
            # occ: literals, Z occupied iff one of them true; thr: q+1 weight counters (lists c[0..r+1]) of the lines through Z
            N=[None]+[counter([t[j_] for t in thr],q+1) for j_ in range(1,r+1)]
            sels=[]
            for p in plist:
                sv=nv(); sels.append(sv)
                for j_ in range(1,r+1):
                    cnt=sum(1 for w in p if w>=j_)
                    for (lit,val) in ([(N[j_][cnt],True)] if cnt>=1 else [])+([(N[j_][cnt+1],False)] if cnt+1<=q+1 else []):
                        if lit is True or lit is False:
                            if lit!=val: cl.append([-sv])
                        else: cl.append([-sv,lit if val else -lit])
            c=list(occ)+sels
            if N[1][q+1] is True: return
            if N[1][q+1] is not False: c.append(N[1][q+1])
            cl.append(c)
        WW={}   # (pi,vi,k) -> counter
        def const_counter(n_):
            return [True]*(min(n_,r+1)+1)+[False]*(r+1-min(n_,r+1))
        for pi,p in enumerate(dirs):
            pa=[dot(p,a[i]) for i in range(m)]
            for vi,v in enumerate(dirs):
                for k in range(q):
                    if v[1]==0:
                        n_=sum(1 for i in range(m) if mul[v[0]][pa[i]]==k)
                        WW[(pi,vi,k)]=const_counter(n_)
                    else:
                        iv=inv[v[1]]
                        WW[(pi,vi,k)]=counter([z[i][pi][mul[sub(k,mul[v[0]][pa[i]])][iv]] for i in range(m)],r+1)
        for vi,v in enumerate(dirs):          # planes rho_v
            if v[1]==0: continue
            iv=inv[v[1]]
            for Z in vecs:
                occ=[y[i][vecs.index((mul[sub(Z[0],mul[v[0]][a[i][0]])][iv],mul[sub(Z[1],mul[v[0]][a[i][1]])][iv]))] for i in range(m)]
                profile_clause(occ,[WW[(pi,vi,dot(dirs[pi],Z))] for pi in range(q+1)])
        for pi,p in enumerate(dirs):          # dual planes
            pa=[dot(p,a[i]) for i in range(m)]
            for Z in vecs:
                occ=[z[i][pi][Z[1]] for i in range(m) if pa[i]==Z[0]]
                profile_clause(occ,[WW[(pi,vi,dot(dirs[vi],Z))] for vi in range(q+1)])
    t0=time.time(); S=Solver(name=SOLVER,bootstrap_with=cl); res=S.solve()
    out=None
    if res:
        mod=set(l for l in S.get_model() if l>0)
        D=[(a[i],vecs[[bi for bi in range(q*q) if y[i][bi] in mod][0]]) for i in range(m)]
        # independent verification of the covering property
        det=lambda x1,x2: sub(mul[x1[0]][x2[1]],mul[x1[1]][x2[0]])
        ok=all(any(det((sub(x1[0],d[0][0]),sub(x1[1],d[0][1])),(sub(x2[0],d[1][0]),sub(x2[1],d[1][1])))==0 for d in D) for x1 in vecs for x2 in vecs)
        out=(D,ok)
    return res,time.time()-t0,top[0],len(cl),out
if __name__=="__main__":
    nun=0; n=0
    for line in open(sys.argv[3]):
        if not line.strip(): continue
        mu=ast.literal_eval(line); n+=1
        res,tm,nvv,ncl,out=solve_instance(mu)
        print(f"instance {n}: {'SAT' if res else 'UNSAT'} ({tm:.1f}s, vars={nvv}, clauses={ncl}) X1={mu}",flush=True)
        if res: print("   COVERING FOUND (columns a|b):",out[0],"verified:",out[1],flush=True)
        else: nun+=1
    print(f"LIFT q={q} m={m} options={OPT} file={sys.argv[3]}: {n} instances, {nun} UNSAT, {n-nun} SAT",flush=True)
