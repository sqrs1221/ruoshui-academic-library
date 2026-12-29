"""Finite review targets; the PDF gives the independent general proofs."""
from itertools import permutations,product
from math import comb
from random import Random
from fractions import Fraction as F
from decimal import Decimal as D,localcontext

rng=Random(111)
checks=0
for n in range(2,7):
    ps=list(permutations(range(n)))
    for _ in range(15):
        x=sorted(rng.sample(range(-12,13),n))
        y=sorted(rng.sample(range(-12,13),n))
        for p in (1,2,4):
            c=[sum(abs(x[i]-y[j])**p for i,j in enumerate(sig)) for sig in ps]
            assert c[0]==min(c)
            if p>1: assert c.count(c[0])==1
            checks+=1
# Enumerate the alternating-colour polygons; crossing uses cyclic order.
def crosses(L,K):
    a,b=sorted(L);c,d=sorted(K)
    return (a<c<b)!=(a<d<b)
for n in range(1,8):
    noncross=0
    for sig in permutations(range(n)):
        edges=[(2*i,2*j+1) for i,j in enumerate(sig)]
        noncross+=not any(crosses(e,f) for i,e in enumerate(edges) for f in edges[i+1:])
    assert noncross==comb(2*n,n)//(n+1)
    checks+=1
# Uniform finite examples of active-edge reduction via exact permutation decomposition.
ps=list(permutations(range(3)))
for mask in range(512):
    E={(i,j) for i,j in product(range(3),repeat=2) if mask>>(3*i+j)&1}
    perms=[p for p in ps if all((i,j) in E for i,j in enumerate(p))]
    if not perms: continue
    P=[[F(sum(p[i]==j for p in perms),3*len(perms)) for j in range(3)] for i in range(3)]
    for i,j in E:
        force={(u,v) for u,v in E if (u==i)==(v==j)}
        hall=all(len({v for u,v in force if S>>u&1})>=S.bit_count() for S in range(8))
        assert (P[i][j]>0)==hall
        checks+=1
    assert all(sum(P[i])==F(1,3) and sum(row[i] for row in P)==F(1,3) for i in range(3))
    checks+=1
print(checks,'exact finite checks')
with localcontext() as ctx:
    ctx.prec=60
    checks=0
    for t in [D(0),D(3).ln(),D(20),D(800)]:
        z=(-t).exp()
        q=z/(1+z)
        V=D(2).ln()-(1+z).ln()
        for r in [D('.125'),D('.5'),D('.9')]:
            f=t*r+D(2).ln()+r*r.ln()+(1-r)*(1-r).ln()
            kl=r*(r/q).ln()+(1-r)*((1-r)/(1-q)).ln()
            assert abs(f-V-kl)<D('1e-54')
            checks+=1
    assert float(D(-800).exp())==0 and (-D(800)).exp()>0
    print(checks+1,'high-precision / double numerical comparisons')
