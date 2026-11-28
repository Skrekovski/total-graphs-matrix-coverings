#!/usr/bin/env python3
# check_covering_bf.py -- independent brute-force check of a covering of M_2(F_9).
# Shares no code with G2_q9_lift_sat*.py.  F_9 = F_3[i]/(i^2+1); the integer k in 0..8 encodes k%3 + (k//3)*i
# (the encoding used by the lift scripts: A(a,b), M(a,b) there).  A set D of matrices is a covering iff for every
# x in M_2(F_9) (all 9^4 = 6561 matrices) there is d in D with det(x-d) = 0.
# Input: a lift log; every line containing "COVERING FOUND (columns a|b):" is parsed; the list is [(a,b),...] with
# a=(a0,a1) the first column and b=(b0,b1) the second column, i.e. d = [[a0,b0],[a1,b1]].
# usage: check_covering_bf.py LOGFILE        or        check_covering_bf.py --selftest
import sys, ast, itertools
class F9:
    __slots__=('r','s')                       # r + s*i, r,s in Z/3
    def __init__(s,r,t=0): s.r=r%3; s.s=t%3
    @staticmethod
    def dec(k): return F9(k%3,k//3)
    def __add__(a,b): return F9(a.r+b.r,a.s+b.s)
    def __sub__(a,b): return F9(a.r-b.r,a.s-b.s)
    def __mul__(a,b): return F9(a.r*b.r-a.s*b.s, a.r*b.s+a.s*b.r)   # i^2 = -1
    def __eq__(a,b): return a.r==b.r and a.s==b.s
    def __hash__(a): return a.r+3*a.s
    def iszero(a): return a.r==0 and a.s==0
EL=[F9.dec(k) for k in range(9)]
def field_check():
    # i^2+1 irreducible over F_3 <=> every nonzero element has an inverse; check distributivity too
    for a in EL:
        if not a.iszero(): assert sum(1 for b in EL if (a*b)==F9(1))==1
        for b in EL:
            for c in EL: assert a*(b+c)==a*b+a*c
    assert len(set(EL))==9
def is_covering(D):
    Dm=[(F9.dec(a[0]),F9.dec(b[0]),F9.dec(a[1]),F9.dec(b[1])) for a,b in D]   # (d11,d12,d21,d22)
    unc=0
    for x11,x12,x21,x22 in itertools.product(EL,repeat=4):
        if not any(((x11-d11)*(x22-d22)-(x12-d12)*(x21-d21)).iszero() for d11,d12,d21,d22 in Dm): unc+=1
    return unc
def selftest():
    field_check()
    # D_0 = {0} u {t E11} u {t E12}, t != 0: a covering with 17 members (known); removing any member must break it
    D0=[((0,0),(0,0))]+[((t,0),(0,0)) for t in range(1,9)]+[((0,0),(t,0)) for t in range(1,9)]
    assert is_covering(D0)==0
    for j in range(len(D0)): assert is_covering(D0[:j]+D0[j+1:])>0
    print("selftest passed (field axioms; D_0 covers; every 16-subset of D_0 fails)")
if __name__=="__main__":
    if sys.argv[1]=="--selftest": selftest(); sys.exit()
    field_check(); n=0
    for line in open(sys.argv[1]):
        if "COVERING FOUND (columns a|b):" in line:
            s=line.split("COVERING FOUND (columns a|b):")[1].rsplit("verified:",1)[0].strip()
            D=ast.literal_eval(s); n+=1
            u=is_covering(D)
            print(f"covering {n}: {len(D)} members, {len(set(map(tuple,D)))} distinct; uncovered matrices: {u} -> {'VALID COVERING' if u==0 else 'NOT a covering'}")
    if n==0: print("no covering found in log")
