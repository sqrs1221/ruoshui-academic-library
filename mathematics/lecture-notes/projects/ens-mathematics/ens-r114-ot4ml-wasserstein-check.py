"""Check selected finite identities/examples in chapter 4; not general theorem proofs."""
from fractions import Fraction as F
from itertools import product
from random import Random
from math import comb, exp, isclose

rng=Random(114)
exact=0
for _ in range(72):
    # Construct two pairs with a common middle marginal; include mass-zero slices.
    P=[[rng.randrange(4) for j in range(3)] for i in range(3)]
    b=[sum(P[i][j] for i in range(3)) for j in range(3)]
    Q=[]
    for j in range(3):
        z=rng.randrange(b[j]+1)
        Q.append([z,b[j]-z])
    G={(i,j,k): F(P[i][j]*Q[j][k],b[j]) if b[j] else F(0)
       for i,j,k in product(range(3),range(3),range(2))}
    assert all(sum(G[i,j,k] for k in range(2))==P[i][j] for i,j in product(range(3),repeat=2))
    assert all(sum(G[i,j,k] for i in range(3))==Q[j][k] for j,k in product(range(3),range(2)))
    exact+=15
for _ in range(100):
    A=sorted(F(rng.randrange(-15,16),3) for i in range(5))
    B=sorted(F(rng.randrange(-15,16),4) for i in range(5))
    Ma=sum(A)/5;Mb=sum(B)/5
    wsq=lambda A,B:sum((a-b)**2 for a,b in zip(A,B))/5
    total=wsq(A,B)
    assert total==(Ma-Mb)**2+wsq([a-Ma for a in A],[b-Mb for b in B])
    s,t=sorted((F(rng.randrange(21),20),F(rng.randrange(21),20)))
    interp=lambda r:[(1-r)*a+r*b for a,b in zip(A,B)]
    assert wsq(interp(s),interp(t))==(t-s)**2*total
    exact+=2
for a,b,r,s in product([F(1,5),F(1,2),F(4,5)],repeat=4):
    markov=lambda r:a+(b-a)*r
    wpcost=lambda s,r:abs(s-r) # 0/1 metric: cost equals unmatched mass, all p
    assert wpcost(markov(r),markov(s))==abs(b-a)*wpcost(r,s)
    exact+=1
for n in range(1,12):
    for p in [F(0),F(1,4),F(1,2),F(3,4),F(1)]:
        assert sum(F(k*k,n*n)*comb(n,k)*p**k*(1-p)**(n-k) for k in range(n+1))==p*p+p*(1-p)/n
        exact+=1
print(exact,'exact finite comparisons')
num=0
def out(A):
    return sorted([sum(z*exp(x*z) for z in A)/sum(exp(x*z) for z in A) for x in A])
for _ in range(100):
    A=sorted(rng.uniform(-1,1) for k in range(6))
    B=sorted(rng.uniform(-1,1) for k in range(6))
    norm=lambda X,Y,p:(sum(abs(x-y)**p for x,y in zip(X,Y))/len(X))**(1/p)
    for p in [1,2,3]:
        assert norm(out(A),out(B),p)<=(2+3*exp(2))*norm(A,B,p)+1e-12
        num+=1
print(num,'finite numerical attention-stability comparisons')
