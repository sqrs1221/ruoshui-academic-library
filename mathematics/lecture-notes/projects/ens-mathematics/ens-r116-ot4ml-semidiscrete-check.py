"""Exact finite comparisons for Chapter 6. Only Python standard library."""
from collections import deque
from fractions import Fraction as F
from itertools import product, permutations

def phase(C, p0, eps, prior=None):
    n=len(C)
    owners=[None]*n
    missing=deque(range(n))
    p=list(p0)
    steps=0
    while missing:
        i=missing.popleft()
        j,k=sorted(range(n),key=lambda j: (C[i][j]+p[j],j))[:2]
        if prior is not None:
            assert p[j]-p0[j] <= n*prior+(n-1)*eps
        p[j]+=C[i][k]+p[k]-C[i][j]-p[j]+eps
        if owners[j] is not None:
            missing.append(owners[j])
        owners[j]=i
        steps+=1
        assert steps <= 1000
        for t,r in enumerate(owners):
            if r is not None:
                assert C[r][t]+p[t] <= min(C[r][q]+p[q] for q in range(n))+eps
    return tuple(p), tuple(owners), steps

nauction=0
for n, costs in [(2,range(-2,3)),(3,range(2))]:
    for v in product(costs, repeat=n*n):
        C=tuple(v[i*n:(i+1)*n] for i in range(n))
        R=max(v)-min(v)
        p=(0,)*n
        prev=None
        best=min(sum(C[r][j] for j,r in enumerate(perm)) for perm in permutations(range(n)))
        for eps in (F(max(R,1)),F(max(R,1),2),F(max(R,1),4),F(max(R,1),8)):
            p, owners, steps=phase(C,p,eps,prev)
            actual=sum(C[i][j] for j,i in enumerate(owners))
            assert 0 <= actual-best <= n*eps
            assert steps <= (n*(R//eps+1) if prev is None else n*n*(1+prev/eps))
            prev=eps
            nauction+=1

C=((0,0),(0,1))
p=(0,0)
prices=[]
prev=None
for e in (F(1),F(1,2),F(1,4)):
    p,_,_=phase(C,p,e,prev)
    prices.append(p)
    prev=e
assert prices==[(2,3),(F(9,2),5),(F(25,4),F(13,2))]
assert prices[-1][0]-prices[-2][0]>2*(F(1,2)+F(1,4))

for i in range(101):
    p=F(i,100)
    difference=2*p-1
    boundary=(1+difference)/2
    assert boundary==p
    # Integrate the two affine-target branches without taking floating-point differences.
    integral_min= p**3/3-p*difference+(1-p)**3/3
    dual=integral_min+p*difference
    assert dual==(p**3+(1-p)**3)/3
    for j in range(21):
        x=F(j,20)
        assert (x*x-difference <= (1-x)**2)==(x<=p)

for m in range(1,101):
    h=F(1,m)
    var=bias=F(0)
    for i in range(1,m+1):
        mu=F(i,m+1)
        var+=h*F(i*(m+1-i),(m+1)**2*(m+2))
        bias+=((i*h-mu)**3-((i-1)*h-mu)**3)/3
    assert var==F(1,6*(m+1))
    assert bias==F(1,6*m*(m+1))
    assert var+bias==F(1,6*m)
    assert m*h**3/12==F(1,12*m*m)

for a,b,s,sgn1,sgn2 in product(range(1,6),range(1,6),range(-5,6),(-1,1),(-1,1)):
    f=(a+b,b,0)
    m=(s*sgn1,s*sgn2)
    r=(sgn1*m[0],-sgn1*m[0]+sgn2*m[1],-sgn2*m[1])
    assert r==(s,0,-s)
    assert abs(sum(x*y for x,y in zip(f,r)))==a*abs(m[0])+b*abs(m[1])

print(f"{nauction} auction phases, 1 warm-start counterexample, 101 cutoffs × 21 probes, "
      f"100 quantization sizes, 1100 path-flow cases: exact checks passed.")
