"""Produce normalized linear spaces for independent exact C lifting search."""
import ast
import json
from pathlib import Path
from linear_lift import Field, equations, rref, check

root=Path(__file__).resolve().parents[1]
out=Path(__file__).resolve().parent
F=Field(9)
paths=sorted((root/'classes').glob('case*_class?.txt'))
with (out/'cases.dat').open('w') as f:
    f.write(str(len(paths))+'\n')
    for path in paths:
        P=[tuple(p) for p,m in ast.literal_eval(path.read_text()) for _ in range(m)]
        m=len(P);n=2*m
        rows=equations(P,F)
        for c in [0,1]:
            row=[0]*n;row[c]=1;rows.append(row)
        j=next(j for j in range(m) if P[j]!=P[0])
        c=next(c for c in [0,1] if P[j][c]!=P[0][c])
        row=[0]*n;row[2*j+c]=1;rows.append(row)
        basis=rref(rows,n,F)
        assert all(check(rows,v,F) for v in basis)
        print(path.name,'normalized dimension',len(basis))
        f.write(f'{path.name} {m} {len(basis)}\n')
        f.write(' '.join(str(c) for p in P for c in p)+'\n')
        for b in basis:f.write(' '.join(map(str,b))+'\n')

