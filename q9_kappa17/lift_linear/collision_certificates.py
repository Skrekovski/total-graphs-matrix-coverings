"""Exact collision certificates: no enumeration of second-column assignments.

Kernel rank is cross-checked over F_3 by expanding each F_9 scalar to a 2x2
multiplication matrix. A class of <9 parallel lines leaves an empty parallel
line, and <9 remaining distinct lines cannot cover that empty line.
"""
import collections
import json
from pathlib import Path
from linear_lift import Field, equations, rref, check


def rank3(rows):
    piv={}
    for raw in rows:
        v=raw[:]
        for j in range(len(v)):
            if not v[j]:continue
            if j in piv:
                c=v[j];v=[(a-c*b)%3 for a,b in zip(v,piv[j])]
            else:
                inv=1 if v[j]==1 else 2
                piv[j]=[(a*inv)%3 for a in v]
                break
    return len(piv)


def expanded_rank(rows):
    expanded=[]
    for row in rows:
        r0=[];r1=[]
        for c in row:
            a,b=c%3,c//3
            r0.extend((a,(-b)%3));r1.extend((b,a))
        expanded.extend((r0,r1))
    return rank3(expanded)


def main():
    here=Path(__file__).resolve().parent
    words=iter((here/'cases.dat').read_text().split());nc=int(next(words));F=Field(9)
    certificates=[]
    for z in range(nc):
        name=next(words);m=int(next(words));dim=int(next(words))
        P=[tuple(int(next(words)) for _ in range(2)) for i in range(m)]
        basis=[[int(next(words)) for _ in range(2*m)] for j in range(dim)]
        rows=equations(P,F)
        for c in (0,1):
            row=[0]*(2*m);row[c]=1;rows.append(row)
        j=next(j for j in range(m) if P[j]!=P[0])
        c=next(c for c in (0,1) if P[j][c]!=P[0][c])
        row=[0]*(2*m);row[2*j+c]=1;rows.append(row)
        assert rref(rows,2*m,F)==basis
        assert all(check(rows,v,F) for v in basis)
        assert expanded_rank(rows)==2*(2*m-dim)
        # Free coordinates in RREF make independence automatic; check again.
        assert len(rref(basis,2*m,F))==2*m-dim
        best=None
        for x in range(9):
            for y in range(9):
                if (x,y) in P:continue
                groups=collections.defaultdict(set)
                for i,(a,b) in enumerate(P):
                    u,v=F.sub[a][x],F.sub[b][y]
                    phi=(1,0) if not u else (F.neg[F.mul[v][F.inv[u]]],1)
                    coeff=tuple(F.add[F.mul[phi[0]][B[2*i]]][F.mul[phi[1]][B[2*i+1]]] for B in basis)
                    groups[phi].add(coeff)
                counts={phi:len(vals) for phi,vals in groups.items()}
                total=sum(counts.values())
                for phi,count in counts.items():
                    if count<9 and total-count<9:
                        cert={'file':name,'normalized_nullity':dim,'rank_over_F3':2*(2*m-dim),
                              'first_column':[x,y],'parallel_normal':list(phi),
                              'parallel_line_bound':count,'other_line_bound':total-count,
                              'all_direction_bounds':[[list(k),v] for k,v in sorted(counts.items())]}
                        if best is None or (total,count,x,y)<best[0]:best=((total,count,x,y),cert)
        assert best is not None,name
        certificates.append(best[1]);print(json.dumps(best[1]),flush=True)
    (here/'collision_certificates.json').write_text(json.dumps(certificates,indent=2)+'\n')
    print('ALL NINE CLASSES EXCLUDED BY LINEAR ALGEBRA AND LINE COLLISIONS',flush=True)


if __name__=='__main__':main()
