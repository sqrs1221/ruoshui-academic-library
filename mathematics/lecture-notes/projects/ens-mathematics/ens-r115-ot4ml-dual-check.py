"""Exact finite checks; not a substitute for the analytic proofs."""
from fractions import Fraction as Q
from itertools import product
from math import inf

def right(C, f):
    return tuple(min(c-x for c,x in zip(col,f)) for col in zip(*C))

def left(C, g):
    return right(tuple(zip(*C)), g)

n_transform = 0
for a,b,c,d,p,q in product(range(-1,3), repeat=6):
    C=((a,b),(c,d))
    f=(p,q)
    g=right(C,f)
    h=left(C,g)
    assert all(f[i] <= h[i] for i in range(2))
    assert all(h[i]+g[j] <= C[i][j] for i,j in product(range(2),repeat=2))
    assert right(C,h)==g
    n_transform += 1

n_tropical=0
C=((0,0,2),(0,2,0),(2,0,0))
for a,b,c,d,e,f,h,k in product(range(-1,2),repeat=8):
    u=(a,b,c); v=(d,e,f)
    assert right(C,tuple(max(p-h,q-k) for p,q in zip(u,v))) == tuple(
        min(x+h,y+k) for x,y in zip(right(C,u),right(C,v)))
    n_tropical+=1

D=((0,1),(1,0))
rows=(Q(3,4),Q(1,4)); cols=rows[::-1]
P=((Q(1,4),Q(1,2)),(Q(0),Q(1,4)))
f=(0,-1); g=(0,1)
assert tuple(map(sum,P))==rows and tuple(map(sum,zip(*P)))==cols
assert right(D,(0,0))==left(D,(0,0))==(0,0)
assert sum(P[i][j]*D[i][j] for i,j in product(range(2),repeat=2))==Q(1,2)
assert sum(x*y for x,y in zip(f,rows))+sum(x*y for x,y in zip(g,cols))==Q(1,2)
assert all(P[i][j]*(D[i][j]-f[i]-g[j])==0 for i,j in product(range(2),repeat=2))

n_quad=0
for x,y,b in product((Q(-2),Q(-1,3),Q(0),Q(1,2),Q(3)),repeat=3):
    f=-b*x; g=b*y-b*b/2
    slack=(x-y)**2/2-f-g
    assert slack==(y-x-b)**2/2
    assert (slack==0)==(y==x+b)
    n_quad+=1

u=tuple(Q(a+b,2) for a,b in zip(C[0],C[1]))
assert right(C, (0,-inf,-inf))==C[0] and right(C,(-inf,0,-inf))==C[1]
assert u==(0,1,1) and left(C,u)==(-1,-1,-1) and right(C,left(C,u))==(1,1,1)
assert right(C,(0,0,0))==tuple(map(min,zip(C[0],C[1])))
print(f"Exact cases: {n_transform} transform matrices, {n_tropical} tropical pairs, {n_quad} quadratic triples, 2 worked finite examples.")
