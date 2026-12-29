"""Finite checks of normalization, rate algebra, and error-transfer constants."""
from fractions import Fraction as Q
from decimal import Decimal as D, getcontext
from itertools import product
from math import comb
getcontext().prec=50

# Critical entropy-potential temperature power: rescaling multiplies the whole unit bound by eps.
for d,numer in product(range(1,13),range(1,15)):
    q=(5*d+1)//2+6
    eps=D(numer)/9
    s=D(3)/5
    assert abs(eps*(1+(s/eps.sqrt())**q)-(eps+s**q*eps**(1-D(q)/2))) < D("1e-38")

# Exact 1D sliced CDF error for Bernoulli laws, controlled via its squared bound.
pairs=0
for n,i in product(range(1,23),range(1,12)):
    p=Q(i,12)
    mean=sum(Q(comb(n,k))*p**k*(1-p)**(n-k)*abs(Q(k,n)-p) for k in range(n+1))
    var=sum(Q(comb(n,k))*p**k*(1-p)**(n-k)*(Q(k,n)-p)**2 for k in range(n+1))
    assert var==p*(1-p)/n
    assert mean*mean<=var<=Q(1,4*n)
    pairs+=1

# Aggregating duplicate coordinates: mean of per-index conditionals with index weights.
P=((Q(1,4),Q(1,12)),(Q(1,12),Q(1,4)),(Q(1,6),Q(1,6)))
for y0,y1 in product(range(-5,6),repeat=2):
    y=(y0,y1)
    assert (3*sum(p*n for p,n in zip(P[0],y))+3*sum(p*n for p,n in zip(P[1],y)))/2 == \
        Q(3,2)*sum((P[0][j]+P[1][j])*y[j] for j in range(2))

# Two point powered cost, and sharp 2e bound for an unregularized approximation tie.
for t,dist,p in product(range(-12,13),range(1,5),range(1,6)):
    a=Q(12+t,24); b=1-a
    need=(a-min(a,b))+(b-min(a,b))
    assert need*dist**p==Q(abs(t),12)*dist**p
for e in range(1,40):
    C=(0,2*e)
    near=(e,e)
    assert max(abs(x-y) for x,y in zip(C,near))==e
    assert abs(min(C)-min(near))==e
    assert C[1]-min(C)==2*e and near[1]==min(near)

# Gaussian log-feature moments calculated via its mgf (exact polynomial exponents).
for u,v in product(range(-10,11),repeat=2):
    assert (u+v)**2-2*(u*u+v*v)==-(u-v)**2
    assert 4*(u+v)**2-4*(u*u+v*v)==8*u*v
print(f"{pairs} exact binomial CDF pairs; 500 exact two-point and 39 objective bounds; "
      "121 duplicate-site cases, 441 exact Gaussian moment checks; 168 high-precision temperature identities.")
