"""Exact finite regression checks for selected arguments; not theorem proofs."""
from fractions import Fraction as F
from itertools import permutations,product
from random import Random

def compositions(n,k):
    if k==1:
        yield (n,)
    else:
        for j in range(n+1):
            for suffix in compositions(n-j,k-1):yield (j,)+suffix

def northwest(a,b):
    n,m=len(a),len(b)
    a,b=list(a),list(b);P=[[0]*m for _ in a]
    i=j=0
    while i<n and j<m:
        q=min(a[i],b[j]);P[i][j]=q
        a[i]-=q;b[j]-=q
        if a[i]==0:i+=1
        if b[j]==0:j+=1
    return P

def feasible_rows(a,b):
    for row in compositions(a[0],3):
        if all(x<=y for x,y in zip(row,b)):
            yield [row,tuple(y-x for x,y in zip(row,b))]

def cost(P,C):
    return sum(p*c for r,s in zip(P,C) for p,c in zip(r,s))

checks=0
for mass in range(1,8):
    for a,b in product(compositions(mass,2),compositions(mass,3)):
        P=northwest(a,b)
        assert [sum(z) for z in P]==list(a)
        assert list(map(sum,zip(*P)))==list(b)
        assert sum(bool(x) for row in P for x in row)<=sum(bool(x) for x in a+b)-1
        for p in (1,2,4):
            C=[[(abs(x-y))**p for y in [-4,1,6]] for x in [-2,3]]
            assert cost(P,C)==min(cost(q,C) for q in feasible_rows(a,b))
            checks+=1
        checks+=3
# Decompose exact random doubly stochastic matrices by a positive-support permutation.
R=Random(113)
for n in range(2,6):
    ps=list(permutations(range(n)))
    for _ in range(32):
        Q=[[F(0) for j in range(n)] for i in range(n)]
        ws=[R.randrange(1,10) for k in range(6)]
        for weight,sig in zip(ws,R.choices(ps,k=6)):
            for i,j in enumerate(sig):Q[i][j]+=F(weight,sum(ws))
        resid=[r[:] for r in Q]
        parts=[]
        while sum(resid[0]):
            sig=next(p for p in ps if all(resid[i][j]>0 for i,j in enumerate(p)))
            q=min(resid[i][j] for i,j in enumerate(sig))
            for i,j in enumerate(sig):resid[i][j]-=q
            parts.append((q,sig))
        assert 1<=len(parts)<=(n-1)**2+1
        assert sum(q for q,p in parts)==1
        assert all(sum(q for q,p in parts if p[i]==j)==Q[i][j] for i,j in product(range(n),repeat=2))
        checks+=3
# Explicit cost comparison and finite integrality example.
C=[[3,1],[2,4]]
assert [cost(P,C) for P in [[[F(1,2),0],[0,F(1,2)]],[[F(1,4)]*2]*2,[[0,F(1,2)],[F(1,2),0]]]]==[F(7,2),F(5,2),F(3,2)]
checks+=3
print(checks,'exact finite comparisons')
