#!/usr/bin/env python3
# G2_q9_lift_sat_m16.py -- strengthened exact lifting step for q=9, m=16.
#
# Same question and same base model as G2_q9_lift_sat.py (which is NOT modified): is there a covering D of M_2(F_q), |D|=m,
# whose multiset of first columns {d e_1 : d in D} is a GIVEN multiset X_1 of AG(2,q)?
# Unknowns: second columns b_i of d_i=(a_i|b_i);  y[i][b] <-> b_i=b,  z[i][phi][c] <-> phi.b_i=c  (phi = q+1 row directions).
#   (C) covering, exact (one clause per matrix x=(x1|x2), x1 not in X_1)            [definition]
#   symmetry: b_1=0, b_2 in {0,e}   (d -> dQ+T, Q=[[1,s],[0,t]], T=(0|b0), fixes all first columns)   [note, Sec. 6]
# Redundant constraints of the old script (letters A,O,P,E; proofs in note/q9_kappa17.pdf):
#   (new option e: near-tight lines of the plane of first columns, see the comment in the code; valid for every covering)
#   A: #{i: phi d_i v=k} <= m-q (Theorem G);  O: lacunary line weights (Corollary L);  P: lacunary profile at points of T
#   (Lemma P) in all planes rho_v and dual planes;  E: tight lines of the plane of first columns.
#
# NEW redundant constraints (letters J, X, V).  Notation: points of PG(3,q) are (v,w), L={(0,w)}, member L_d={(v,dv)};
# the plane rho_v={(lambda v,w)} through L has affine points w, and mu_v(Y)=#{i: d_i v=Y}.  Dually, for a row direction phi,
# k_phi(psi)=#{i: phi d_i=psi} is the number of members in the plane sigma_{phi,psi}={(v,x): phi.x=psi.v} (the planes through the
# point R_phi=(0,u), phi.u=0, of L other than ... i.e. all planes through R_phi not containing L).
# v and phi ALWAYS run over ONE representative per point of PG(1,q) (the list `dirs`), and pairs are UNORDERED.
#
#  J  [note, Theorem 4.6(e)]:  for q=9, m=16 the number J of unordered pairs {d,d'} of
#     D with det(d-d')=0 is at most 2E <= 32.  (Env JMAX; default 32 for (q,m)=(9,16), otherwise off.)
#  X  [note, Theorem 4.6(c),(e),(f) and Lemma 3.4(iv)], q=9, m=16:
#        mu_v(Y) <= 4 for all v,Y (Baer lemma, note Lemma 3.4(iv));          dual: k_phi(psi) <= 4   [Thm B(f): duality]
#        E  = sum_v sum_Y (mu_v(Y)-1)^+ <= 16   (Thm B(c));                    dual: E* = sum_phi sum_psi (k_phi(psi)-1)^+ <= 16
#        E - E_rho <= 15 for EVERY plane rho=rho_v (Thm B(c));                 dual: E* - E*_R <= 15 for every R=R_phi
#        at most 5 points (v,Y) with mu_v(Y)=4, at most 8 with mu_v(Y)>=3 (Thm B(e));   dual: the same for k_phi(psi)
#     These are symmetric statements about ALL planes / ALL directions; no direction R_0 is singled out, so they
#     are compatible with the reduction of the first-column multiset modulo AGammaL(2,9) and with the normalisation b_1=0,
#     b_2 in {0,e} (both act by collineations fixing L, which preserve mu, k, E, E*, J).
#     (Env EG, ES, QUAD, TRIP, MUG: bounds for E, E*, number of quadruple points/planes, number of points/planes of
#     multiplicity >=3, max multiplicity; defaults 16,16,5,8,4 for (9,16); otherwise off = large.)
#  D  (needs X) [note, Theorem 4.6(d)]: at least 2 planes through L with E_rho<=1, at least 5 with E_rho<=2; dually for points of L.
#  V  [note, Lemma 4.2(c); valid for EVERY covering and EVERY m, since its
#     proof uses only Jamison's bound and the covering property]:  let n be a free line (meets L in R, meets no member) and
#     sigma a plane through n not containing L.  Then  ell(sigma) + exc(sigma) <= m-q+1,  where ell = number of lines of sigma
#     through R meeting S and exc(sigma)=sum_{Y in sigma}(mu(Y)-1)^+.
#     Coordinates: sigma=sigma_{phi,psi}; member i meets the line {(v',x)} (v' fixed) of sigma through R_phi iff
#     phi d_i v' = psi.v'; so ell = #{v': W(phi,v',psi.v')>=1}, W(phi,v,k)=#{i: phi d_i v=k}; sigma contains a free line iff some
#     W(phi,v',psi.v')=0 (then no member lies in sigma); the points of sigma off L are the (v',Y), phi.Y=psi.v', hence
#        exc(sigma_{phi,psi}) = sum_{v'} sum_{Y: phi.Y=psi.v'} (mu_{v'}(Y)-1)^+ .
#     Dual form (transposition is a polarity fixing L; note Sec. 2, duality):
#     for a point Z of rho_v on a free line:  #{phi: W(phi,v,phi.Z)>=1} + sum_phi sum_{psi: psi.v=phi.Z} (k_phi(psi)-1)^+ <= m-q+1.
#     Env VDEPTH (default: full) = how many excess units per point are counted (1: only "multiple or not"; sound for any value,
#     because counting fewer excess units weakens the constraint).
#     The second statement of (S5), T(sigma) <= -16, is NOT implemented.
#
# The constraints J, X are proved ONLY for q=9, m=16.  For other (q,m) they are off unless the env bounds are given
# (used for the encoding tests in G2_q9_lift_m16_validate.py).  V is valid for all (q,m).
#
# usage: G2_q9_lift_sat_m16.py q m solutionsfile [options, default AOPEeJXDV] [solver]    (one multiset per line: [((x,y),mu),...])
# A returned covering is verified on all q^4 matrices by independent code.
import sys, time, ast, os
from collections import Counter
from pysat.solvers import Solver

def setup(q_, m_):
    global q, m, r, add, mul, neg, inv, sub, vecs, dirs, dot, VI
    q=q_; m=m_; r=m-q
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
    VI={v:i for i,v in enumerate(vecs)}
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
_PATT={}
def patterns():
    key=(q,m)
    if key in _PATT: return _PATT[key]
    P=[]
    def rec(k,left,f,w):
        if k==q:
            if left==0 and all(f[d]==0 for d in range(m-q+1,q)): P.append(tuple(w))
            return
        for a in range(0,min(r,left)+1):
            g=f
            for _ in range(a): g=pmul(g,k)
            rec(k+1,left-a,g,w+[a])
    rec(0,m,[1],[])
    _PATT[key]=P; return P

def defaults():
    big=10**6
    if (q,m)==(9,16): d=dict(JMAX=32,EG=16,ES=16,QUAD=5,TRIP=8,MUG=4,EDIFF=15)
    else: d=dict(JMAX=big,EG=big,ES=big,QUAD=big,TRIP=big,MUG=big,EDIFF=big)
    for k in list(d):
        if os.environ.get(k) is not None: d[k]=int(os.environ[k])
    d['D1'],d['D2']=(2,5) if (q,m)==(9,16) else (0,0)
    for k in ('D1','D2'):
        if os.environ.get(k) is not None: d[k]=int(os.environ[k])
    d['VDEPTH']=int(os.environ.get('VDEPTH','99'))
    return d

def build(mu, OPT, par=None, cover=True, sym=True):
    """returns (clauses, nvars, y, z, a).  cover=False omits (C); sym=False omits the normalisation b_1=0, b_2 in {0,e}."""
    if par is None: par=defaults()
    PATT=patterns() if ('O' in OPT or 'P' in OPT) else []
    a=[p for p,k in mu for _ in range(k)]; assert len(a)==m
    j=[i for i in range(m) if a[i]!=a[0]][0]; a[1],a[j]=a[j],a[1]     # members 0 and 1 must have different first columns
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
        for bi,b in enumerate(vecs): cl.append([-z[i][0][dot(dirs[0],b)],-z[i][q][dot(dirs[q],b)],y[i][bi]])
    # (C)
    if cover:
        Aset=set(a)
        for x1 in vecs:
            if x1 in Aset: continue
            for x2 in vecs:
                c=[]
                for i in range(m):
                    pi=orth((sub(x1[0],a[i][0]),sub(x1[1],a[i][1])))
                    c.append(z[i][pi][dot(dirs[pi],x2)])
                cl.append(c)
    if sym:
        cl.append([y[0][VI[(0,0)]]])
        u=(sub(a[1][0],a[0][0]),sub(a[1][1],a[0][1])); e=(1,0) if u[1] else (0,1)
        cl.append([y[1][VI[(0,0)]],y[1][VI[e]]])
    def counter(lits,kmax):
        # c[j] (j=0..kmax): literal / constant equivalent to "at least j of lits are true"; lits may contain True/False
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
    def forbid(l):      # l must be false
        if l is True: cl.append([])
        elif l is not False: cl.append([-l])
    # ---- line weights W(phi,v,k) = #{i: phi d_i v = k}, as counters up to r+1 ----
    WW={}
    def const_counter(n_):
        return [True]*(min(n_,r+1)+1)+[False]*(r+1-min(n_,r+1))
    needW=any(ch in OPT for ch in 'AOPVvw')
    if needW:
        for pi,p in enumerate(dirs):
            pa=[dot(p,a[i]) for i in range(m)]
            for vi,v in enumerate(dirs):
                for k in range(q):
                    if v[1]==0:
                        n_=sum(1 for i in range(m) if mul[v[0]][pa[i]]==k)
                        WW[(pi,vi,k)]=const_counter(n_)
                    else:
                        iv=inv[v[1]]         # phi d v = v1*(phi.a) + v2*(phi.b)
                        WW[(pi,vi,k)]=counter([z[i][pi][mul[sub(k,mul[v[0]][pa[i]])][iv]] for i in range(m)],r+1)
    if 'A' in OPT:
        for key,c in WW.items():
            if dirs[key[1]][1]==0: continue          # plane of first columns: fixed data (as in the old script)
            forbid(c[r+1])
    if 'O' in OPT:
        memo={}; nodes=[]
        def bld(level,sufs):
            key=(level,sufs)
            if key in memo: return memo[key]
            if level==q: memo[key]=-1; return -1
            ch={}
            for w0 in sorted(set(s_[0] for s_ in sufs)): ch[w0]=bld(level+1,frozenset(s_[1:] for s_ in sufs if s_[0]==w0))
            nodes.append((level,ch)); memo[key]=len(nodes)-1; return len(nodes)-1
        root=bld(0,frozenset(PATT))
        for pi,p in enumerate(dirs):
            for vi,v in enumerate(dirs):
                if v[1]==0: continue
                W=[WW[(pi,vi,k)] for k in range(q)]
                yv=[nv() for _ in nodes]; cl.append([yv[root]])
                for nd,(level,ch) in enumerate(nodes):
                    c=W[level]
                    for w0 in range(0,r+1):
                        clause=[-yv[nd]]
                        if w0>=1:
                            if c[w0] is False: continue
                            if c[w0] is not True: clause.append(-c[w0])
                        if c[w0+1] is True: continue
                        if c[w0+1] is not False: clause.append(c[w0+1])
                        if w0 in ch:
                            if ch[w0]==-1: continue
                            clause.append(yv[ch[w0]])
                        cl.append(clause)
    if 'E' in OPT:
        # (E) tight lines of the plane rho_1 -- copied unchanged from G2_q9_lift_sat.py (see the comment there)
        cnt_a=Counter(a)
        for pi,p in enumerate(dirs):
            a0=(neg[p[1]],p[0])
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
                        pp=(sub(psi[0],mul[ci][p[0]]),sub(psi[1],mul[ci][p[1]]))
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
    if 'e' in OPT:
        # (e) NEAR-TIGHT lines of the plane rho_1 (new; same argument as (E); valid for EVERY covering and every m):
        # let g={a: phi.a=k} be a line of rho_1 met by exactly m-q-1 members, w a point of g of weight 0, and sigma_s a plane
        # through g, other than rho_1, containing no member.  The q lines of sigma_s through w other than g meet rho_1 only in
        # w (not on L), so they are skew to L and each of them meets a member.  A member meeting g meets sigma_s in a point of g
        # other than w, hence meets none of these q lines.  Each of the q+1 members NOT meeting g has exactly one point in
        # sigma_s, which is off g and so lies on exactly one of the q lines.  So q+1 points lie on q lines, each line has at
        # least one: exactly one line carries two of them and no line carries three; in particular NO TWO DISTINCT lines carry
        # two or more.  (Coordinates kappa_i of the line through w and the point of member i: as in (E).)
        cnt_a=Counter(a)
        for pi,p in enumerate(dirs):
            a0=(neg[p[1]],p[0])
            psi=[pp for pp in dirs if dot(pp,a0)!=0][0]; ps_=inv[dot(psi,a0)]; psi=(mul[ps_][psi[0]],mul[ps_][psi[1]])
            for k in range(q):
                on=[i for i in range(m) if dot(p,a[i])==k]
                if len(on)!=m-q-1: continue
                off=[i for i in range(m) if dot(p,a[i])!=k]; assert len(off)==q+1
                for w in vecs:
                    if dot(p,w)!=k or w in cnt_a: continue
                    info=[]
                    for i in off:
                        ci=mul[dot(psi,(sub(a[i][0],w[0]),sub(a[i][1],w[1])))][inv[sub(dot(p,a[i]),k)]]
                        pp=(sub(psi[0],mul[ci][p[0]]),sub(psi[1],mul[ci][p[1]]))
                        eta=pp[0] if pp[0] else pp[1]; ie=inv[eta]
                        di=dirs.index((mul[ie][pp[0]],mul[ie][pp[1]]))
                        info.append((i,ci,di,ie))
                    for s_ in range(q):
                        guard=[z[i][pi][s_] for i in on]
                        tv=[nv() for _ in range(q)]             # tv[kap] <- line kap carries >= 2 points (given no member in sigma_s)
                        for kap in range(q):
                            lits=[z[i][di][mul[sub(kap,mul[s_][ci])][ie]] for (i,ci,di,ie) in info]
                            for x1 in range(len(lits)):
                                for x2 in range(x1):
                                    cl.append([-lits[x1],-lits[x2],tv[kap]]+guard)
                                    for x3 in range(x2): cl.append([-lits[x1],-lits[x2],-lits[x3]]+guard)     # no line carries three
                            cl.append(lits+guard)                                                      # every line carries one
                        for k1 in range(q):
                            for k2 in range(k1): cl.append([-tv[k1],-tv[k2]]+guard)                    # at most one line carries two
    if 'P' in OPT:
        plist=sorted(set(tuple(sorted([x for x in w if x],reverse=True)) for w in PATT))
        def profile_clause(occ,thr):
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
        for vi,v in enumerate(dirs):          # planes rho_v
            if v[1]==0: continue
            iv=inv[v[1]]
            for Z in vecs:
                occ=[y[i][VI[(mul[sub(Z[0],mul[v[0]][a[i][0]])][iv],mul[sub(Z[1],mul[v[0]][a[i][1]])][iv])]] for i in range(m)]
                profile_clause(occ,[WW[(pi,vi,dot(dirs[pi],Z))] for pi in range(q+1)])
        for pi,p in enumerate(dirs):          # dual planes
            pa=[dot(p,a[i]) for i in range(m)]
            for Z in vecs:
                occ=[z[i][pi][Z[1]] for i in range(m) if pa[i]==Z[0]]
                profile_clause(occ,[WW[(pi,vi,dot(dirs[vi],Z))] for vi in range(q+1)])
    # ---- J: unordered intersecting pairs  [note, Theorem 4.6(e): J <= 2E <= 32 for q=9, m=16] ----
    if 'J' in OPT and par['JMAX']<m*m:
        lits=[]
        for i in range(m):
            for j2 in range(i):
                if a[i]==a[j2]: lits.append(True); continue        # same point of rho_{e_1}: the two members meet there
                # a_i != a_j: det(d_i-d_j)=0 iff b_i-b_j parallel to a_i-a_j iff phi.b_i=phi.b_j for phi orthogonal to a_i-a_j
                pi=orth((sub(a[i][0],a[j2][0]),sub(a[i][1],a[j2][1])))
                pv=nv(); lits.append(pv)
                for c in range(q): cl.append([-z[i][pi][c],-z[j2][pi][c],pv])     # (only "meet -> pv" is needed for an upper bound)
        c=counter(lits,par['JMAX']+1); forbid(c[par['JMAX']+1])
    # ---- X: excess bounds ----
    EX={}; EXS={}     # EX[(vi,Y)] = [lit "mu_v(Y)>=2", ">=3", ...];  EXS[(pi,psi)] = the same for k_phi(psi)
    if any(ch in OPT for ch in 'XVvw'):
        cap=min(par['MUG'],r)+1 if 'X' in OPT else r+1         # counters up to cap; multiplicities > r are impossible under (A) anyway
        cap=max(cap,2)
        if par.get('CAP'): cap=par['CAP']                      # (validation only: exact multiplicities up to CAP)
        for vi,v in enumerate(dirs):
            for Y in vecs:
                if v[1]==0:
                    n_=sum(1 for i in range(m) if (mul[v[0]][a[i][0]],mul[v[0]][a[i][1]])==Y)
                    c=[True]*(min(n_,cap)+1)+[False]*(cap-min(n_,cap))
                else:
                    iv=inv[v[1]]       # d_i v = Y  <=>  b_i = (Y - v1 a_i)/v2
                    c=counter([y[i][VI[(mul[sub(Y[0],mul[v[0]][a[i][0]])][iv],mul[sub(Y[1],mul[v[0]][a[i][1]])][iv])]] for i in range(m)],cap)
                EX[(vi,Y)]=c
        for pi,p in enumerate(dirs):
            pa=[dot(p,a[i]) for i in range(m)]
            for psi in vecs:           # phi d_i = psi  <=>  phi.a_i = psi_1 and phi.b_i = psi_2
                c=counter([z[i][pi][psi[1]] for i in range(m) if pa[i]==psi[0]],cap)
                EXS[(pi,psi)]=c
    if 'X' in OPT:
        for (tab,eb) in ((EX,par['EG']),(EXS,par['ES'])):
            mug=par['MUG']
            if mug+1<=cap:
                for key,c in tab.items(): forbid(c[mug+1])                     # mu <= 4  [Baer lemma]  /  k <= 4 [dual]
            hi=min(mug,cap-1) if mug+1<=cap else cap
            perdir=[[l for Y in vecs for l in tab[(di,Y)][2:hi+1] if l is not False] for di in range(q+1)]
            allex=[l for row in perdir for l in row]
            if eb<m*m:
                c=counter(allex,eb+1); forbid(c[eb+1])                         # E <= 16  [note, Theorem 4.6(c)]  /  E* <= 16 [B(f)]
                # E - E_rho <= 15 for every rho [Thm B(c)]:  given E <= eb, this says: E-E_rho >= EDIFF+1 is impossible
                ed=par['EDIFF']
                if ed<eb:
                    for di in range(q+1):
                        rest=[l for dj in range(q+1) if dj!=di for l in perdir[dj]]
                        c2=counter(rest,ed+1); forbid(c2[ed+1])
            # D  [note, Theorem 4.6(d): at least two planes rho through L have E_rho <= 1 and at least five have E_rho <= 2;
            #     dually for the points R of L (Thm B(f))].  Symmetric statement about all q+1 planes (the plane of first columns
            #     is one of them and is counted with its actual, fixed E_rho).  Env D1, D2 (defaults 2, 5 for (9,16); else off).
            if 'D' in OPT and (par.get('D1',0)>0 or par.get('D2',0)>0):
                ge2=[]; ge3=[]
                for di in range(q+1):
                    cc=counter(perdir[di],3); ge2.append(cc[2]); ge3.append(cc[3])
                if par.get('D1',0)>0:
                    kk=q+1-par['D1']; c=counter(ge2,kk+1) if kk>=0 else [True]; forbid(c[-1])     # #{planes with E_rho >= 2} <= q+1-D1
                if par.get('D2',0)>0:
                    kk=q+1-par['D2']; c=counter(ge3,kk+1) if kk>=0 else [True]; forbid(c[-1])     # #{planes with E_rho >= 3} <= q+1-D2
            if par['QUAD']<m*m and hi>=4:
                ql=[tab[key][4] for key in tab if tab[key][4] is not False]
                c=counter(ql,par['QUAD']+1); forbid(c[par['QUAD']+1])          # <= 5 quadruple points  [Thm B(e)] / planes [B(f)]
            if par['TRIP']<m*m and hi>=3:
                tl=[tab[key][3] for key in tab if tab[key][3] is not False]
                c=counter(tl,par['TRIP']+1); forbid(c[par['TRIP']+1])          # <= 8 points of multiplicity >= 3  [Thm B(e)] / dual
    # ---- V: (S5) first statement, Lemma L:plane(c): ell(sigma)+exc(sigma) <= m-q+1 for planes through a free line, and its dual ----
    if any(ch in OPT for ch in 'Vvw'):       # V = both forms; v = primal form only, w = dual form only (for the validation)
        K=m-q+1; dep=par['VDEPTH']
        def s5(wl,exl):
            # wl: the q+1 literals "line t (through R resp. Z) has positive weight"; exl: excess-unit literals
            if all(w is True for w in wl): return
            lits=[w for w in wl if w is not False]+[l for l in exl if l is not False]
            if len(lits)<=K: return
            c=counter(lits,K+1)
            if c[K+1] is False: return
            for w in wl:                     # (some line free) -> count <= K
                if w is True: continue
                if c[K+1] is True: cl.append([w] if w is not False else [])
                else: cl.append([-c[K+1]]+([w] if w is not False else []))
        for pi,p in enumerate(dirs):          # primal: planes sigma_{phi,psi}
            if 'V' not in OPT and 'v' not in OPT: break
            for psi in vecs:
                wl=[WW[(pi,vi,dot(psi,dirs[vi]))][1] for vi in range(q+1)]
                exl=[]
                for vi in range(q+1):
                    kk=dot(psi,dirs[vi])
                    for Y in vecs:
                        if dot(p,Y)==kk: exl+=EX[(vi,Y)][2:2+dep]
                s5(wl,exl)
        for vi,v in enumerate(dirs):          # dual: points Z of rho_v
            if 'V' not in OPT and 'w' not in OPT: break
            for Z in vecs:
                wl=[WW[(pi,vi,dot(dirs[pi],Z))][1] for pi in range(q+1)]
                exl=[]
                for pi in range(q+1):
                    kk=dot(dirs[pi],Z)
                    for psi in vecs:
                        if dot(psi,v)==kk: exl+=EXS[(pi,psi)][2:2+dep]
                s5(wl,exl)
    return cl,top[0],y,z,a

def verify_cover(D):
    det=lambda x1,x2: sub(mul[x1[0]][x2[1]],mul[x1[1]][x2[0]])
    return all(any(det((sub(x1[0],d[0][0]),sub(x1[1],d[0][1])),(sub(x2[0],d[1][0]),sub(x2[1],d[1][1])))==0 for d in D) for x1 in vecs for x2 in vecs)

def solve_instance(mu,OPT,SOLVER='cadical153'):
    cl,nvars,y,z,a=build(mu,OPT)
    t0=time.time(); S=Solver(name=SOLVER,bootstrap_with=cl); res=S.solve()
    out=None
    if res:
        mod=set(l for l in S.get_model() if l>0)
        D=[(a[i],vecs[[bi for bi in range(q*q) if y[i][bi] in mod][0]]) for i in range(m)]
        out=(D,verify_cover(D))
    return res,time.time()-t0,nvars,len(cl),out

if __name__=="__main__":
    setup(int(sys.argv[1]),int(sys.argv[2]))
    OPT=sys.argv[4] if len(sys.argv)>4 else 'AOPEeJXDV'
    SOLVER=sys.argv[5] if len(sys.argv)>5 else 'cadical153'
    print(f"G2_q9_lift_sat_m16.py q={q} m={m} options={OPT} solver={SOLVER} bounds={defaults()}",flush=True)
    nun=0; n=0
    for line in open(sys.argv[3]):
        if not line.strip(): continue
        mu=ast.literal_eval(line); n+=1
        res,tm,nvv,ncl,out=solve_instance(mu,OPT,SOLVER)
        print(f"instance {n}: {'SAT' if res else 'UNSAT'} ({tm:.1f}s, vars={nvv}, clauses={ncl}) X1={mu}",flush=True)
        if res: print("   COVERING FOUND (columns a|b):",out[0],"verified:",out[1],flush=True)
        else: nun+=1
    print(f"LIFT q={q} m={m} options={OPT} file={sys.argv[3]}: {n} instances, {nun} UNSAT, {n-nun} SAT",flush=True)
