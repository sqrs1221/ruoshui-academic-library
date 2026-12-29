"""Exact or high-precision finite verifications for the Chapter 9 edition."""
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from itertools import product
from math import exp, log
getcontext().prec=58
tol=D('1e-45')

def hil(u,v):
    vals=[(x/y).ln() for x,y in zip(u,v)]
    return max(vals)-min(vals)

def mat(K,v):
    return tuple(sum(x*y for x,y in zip(row,v)) for row in K)

def proj(K,a,b,v):
    u=tuple(x/y for x,y in zip(a,mat(K,v)))
    w=tuple(x/y for x,y in zip(b,mat(tuple(zip(*K)),u)))
    return u,w

count=0
for flat in product(range(1,4),repeat=4):
    K=(tuple(map(D,flat[:2])),tuple(map(D,flat[2:])))
    η=max(K[0][0]*K[1][1]/(K[0][1]*K[1][0]),K[0][1]*K[1][0]/(K[0][0]*K[1][1]))
    λ=(η.sqrt()-1)/(η.sqrt()+1)
    a=(D(2)/5,D(3)/5); b=a[::-1]
    for i,j in product(range(1,5),repeat=2):
        v=(D(i),D(1)); w=(D(1),D(j))
        assert hil(mat(K,v),mat(K,w))<=λ*hil(v,w)+tol
        _,v1=proj(K,a,b,v)
        _,w1=proj(K,a,b,w)
        assert hil(v1,w1)<=λ**2*hil(v,w)+tol
        count+=1

# Scalar optimal value from the unique solution to the 2×2 cross-ratio equation.
def opt2(C,a,b,eps):
    lo=max(D(0),a[0]+b[0]-1); hi=min(a[0],b[0])
    ratio=(-(C[0][0]+C[1][1]-C[0][1]-C[1][0])/eps).exp()
    for _ in range(165):
        t=(lo+hi)/2
        if t*(1-a[0]-b[0]+t)<ratio*(a[0]-t)*(b[0]-t):
            lo=t
        else:
            hi=t
    t=(lo+hi)/2
    P=((t,a[0]-t),(b[0]-t,1-a[0]-b[0]+t))
    return sum(P[i][j]*(C[i][j]+eps*(P[i][j]/(a[i]*b[j])).ln())
               for i,j in product(range(2),repeat=2))

ng=0
for d,e in product(range(1,5),repeat=2):
    C=((D(0),D(d)),(D(e),D(0)))
    a=(D(1)/4,D(3)/4); b=a[::-1]; eps=D(1)
    K=tuple(tuple((-x/eps).exp() for x in row) for row in C)
    V=opt2(C,a,b,eps); v=(D(1),D(1))
    M=max(map(max,C)); old=None
    for ell in range(1,21):
        u,v=proj(K,a,b,v)
        obj=eps*(sum(a[i]*(u[i]/a[i]).ln() for i in range(2))+
                 sum(b[j]*(v[j]/b[j]).ln() for j in range(2)))
        row=tuple(u[i]*sum(K[i][j]*v[j] for j in range(2)) for i in range(2))
        res=sum(abs(x-y) for x,y in zip(row,a))
        gap=V-obj
        assert -tol<=gap<=2*M*M/(eps*ell)+tol
        assert gap<=M*res+tol
        if old is not None:
            assert old-gap+tol>=eps*oldres**2/2
        old,oldres=gap,res
        ng+=1

K=((F(1),F(1)),(F(1),F(2)))
a=b=(F(1,2),F(1,2))
u,v=proj(K,a,b,(F(1),F(1)))
assert u==(F(1,4),F(1,6)) and v==(F(6,5),F(6,7))
row=tuple(u[i]*mat(K,v)[i] for i in range(2))
assert row==(F(18,35),F(17,35)) and sum(abs(x-y) for x,y in zip(row,a))==F(1,35)
assert exp(-1000)==0 and exp(-1001)==0
assert abs((-1000+log(1+exp(-1)))-float(-D(1000)+(1+(-D(1)).exp()).ln()))<1e-12
for mat3 in (
    ((D('.950'),D('.018'),D('.032')),(D('.042'),D('.880'),D('.078')),(D('.008'),D('.102'),D('.890'))),
):
    assert all(sum(col)==1 for col in zip(*mat3))
print(f"{count} Birkhoff and full-cycle contraction pairs; {ng} dual gap and descent states; "
      "1 exact residual example; 1 underflow example; column-stochasticity check passed.")
