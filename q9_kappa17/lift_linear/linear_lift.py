"""Independent next-to-leading fibre obstruction; field codes match the class files in ../classes/ (a+bi coded a+3b, i^2=-1).

For fixed first columns a_i, covering implies that the degree m-1 part of
prod_i(det(a_i-x,u+b_i)) belongs to (u0^q,u1^q), if q>=3 and
q+1<=m<=2q-2. Its coefficients are linear in the unknown b_i.
"""
import ast
import itertools
import json
from pathlib import Path


class Field:
    def __init__(self, q):
        self.q = q
        if q == 9:
            add = lambda a,b: (a%3+b%3)%3+3*((a//3+b//3)%3)
            mul = lambda a,b: (a%3*b%3-(a//3)*(b//3))%3+3*((a%3*(b//3)+(a//3)*(b%3))%3)
        elif q in (4,8,16,25):
            p,h,mod={4:(2,2,[1,1,1]),8:(2,3,[1,1,0,1]),
                     16:(2,4,[1,1,0,0,1]),25:(5,2,[2,0,1])}[q]
            def digits(a):return [(a//p**i)%p for i in range(h)]
            def code(a):return sum(c*p**i for i,c in enumerate(a))
            def add(a,b):return code([(x+y)%p for x,y in zip(digits(a),digits(b))])
            def mul(a,b):
                aa,bb=digits(a),digits(b);cc=[0]*(2*h-1)
                for i in range(h):
                    for j in range(h):cc[i+j]=(cc[i+j]+aa[i]*bb[j])%p
                for i in range(2*h-2,h-1,-1):
                    t=cc[i]
                    for j in range(h+1):cc[i-h+j]=(cc[i-h+j]-t*mod[j])%p
                return code(cc[:h])
        else:
            assert all(q%d for d in range(2,int(q**0.5)+1))
            add = lambda a,b: (a+b)%q
            mul = lambda a,b: (a*b)%q
        self.add = [[add(a,b) for b in range(q)] for a in range(q)]
        self.mul = [[mul(a,b) for b in range(q)] for a in range(q)]
        self.neg = [next(b for b in range(q) if add(a,b)==0) for a in range(q)]
        self.inv = [0]+[next(b for b in range(1,q) if mul(a,b)==1) for a in range(1,q)]
        self.sub = [[add(a,self.neg[b]) for b in range(q)] for a in range(q)]

    def pmul(self, f, c0, c1):
        g = [0]*(len(f)+1)
        for i,c in enumerate(f):
            g[i] = self.add[g[i]][self.mul[c][c0]]
            g[i+1] = self.add[g[i+1]][self.mul[c][c1]]
        return g


def rref(rows, n, F):
    rows=[r[:] for r in rows if any(r)]
    piv=[]
    for c in range(n):
        k=next((k for k in range(len(piv),len(rows)) if rows[k][c]),None)
        if k is None: continue
        j=len(piv); rows[j],rows[k]=rows[k],rows[j]
        rows[j]=[F.mul[F.inv[rows[j][c]]][x] for x in rows[j]]
        for k in range(len(rows)):
            if k!=j and rows[k][c]:
                t=rows[k][c]
                rows[k]=[F.sub[x][F.mul[t][y]] for x,y in zip(rows[k],rows[j])]
        piv.append(c)
    basis=[]
    for c in range(n):
        if c not in piv:
            v=[0]*n;v[c]=1
            for k,p in enumerate(piv): v[p]=F.neg[rows[k][c]]
            basis.append(v)
    return basis


def equations(P,F):
    m=len(P);q=F.q
    assert q>=3 and q+1<=m<=2*q-1
    rows=[]
    for x in itertools.product(range(q),repeat=2):
        if x in P:
            rows.extend([[0]*(2*m) for _ in range(m-q,q)])
            continue
        w=[(F.sub[a][x[0]],F.sub[b][x[1]]) for a,b in P]
        full=[1]
        for a,b in w:full=F.pmul(full,a,F.neg[b])
        partial=[]
        for a,b in w:
            if a:
                f=[];previous=0
                for k in range(m):
                    previous=F.mul[F.inv[a]][F.sub[full[k]][F.mul[F.neg[b]][previous]]]
                    f.append(previous)
            else:
                f=[F.mul[c][F.inv[F.neg[b]]] for c in full[1:]]
            partial.append(f)
        for k in range(m-q,q):
            row=[]
            for i,(a,b) in enumerate(w):
                c=partial[i][k]
                row.extend((F.neg[F.mul[b][c]],F.mul[a][c]))
            rows.append(row)
    return rows


def check(rows,B,F):
    for row in rows:
        s=0
        for x,y in zip(row,B):s=F.add[s][F.mul[x][y]]
        if s:return False
    return True


def main():
    root=Path(__file__).resolve().parents[1]
    F=Field(9)
    for p in sorted((root/'classes').glob('case*_class*.txt')):
        for line in p.read_text().splitlines():
            if not line.strip():continue
            P=[tuple(a) for a,mult in ast.literal_eval(line) for _ in range(mult)]
            rows=equations(P,F);basis=rref(rows,2*len(P),F)
            assert all(check(rows,b,F) for b in basis)
            # Three universal symmetries: b_i = constant + scalar*a_i.
            for B in ([1,0]*len(P),[0,1]*len(P),[c for a in P for c in a]):assert check(rows,B,F)
            print(json.dumps({'file':p.name,'m':len(P),'rank':2*len(P)-len(basis),'nullity':len(basis),'basis':basis}),flush=True)


if __name__=='__main__':main()
