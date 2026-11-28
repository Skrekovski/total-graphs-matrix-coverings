# xb.py -- builds the Baer multiset X_B of AG(2,9) (15 points) and prints it as a dict for check_derivative.py
def A(a,b): return (a%3+b%3)%3+3*((a//3+b//3)%3)
def M(a,b):
    a0,a1,b0,b1=a%3,a//3,b%3,b//3
    return ((a0*b0-a1*b1)%3)+3*((a0*b1+a1*b0)%3)
inv={a:[b for b in range(9) if M(a,b)==1][0] for a in range(1,9)}
w=3   # the element i
mu={}
for a in range(3):
    for b in range(3):
        d=inv[A(a,w)]; mu[(d,M(b,d))]=1          # B \ l : old points (a,1,b)
for t in range(9):
    if t>=3: mu[(0,t)]=1                         # l \ B : old points (1,0,t), t not in F_3
assert len(mu)==15
print(repr(mu))
