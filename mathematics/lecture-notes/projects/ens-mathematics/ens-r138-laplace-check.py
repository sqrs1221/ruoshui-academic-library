from fractions import Fraction as Q
from math import radians, sin, cos, atan2, isclose

for x in (Q(-2), Q(-3,4), Q(0), Q(1,4), Q(1), Q(11)):
    for n in range(1,10):
        s=sum((-x)**k for k in range(n))
        assert Q(1,1+x)-s == (-x)**n/(1+x)
        if abs(x)>1:
            t=sum((-1)**(k-1)/x**k for k in range(1,n+1))
            assert Q(1,1+x)-t == (-1)**n/(x**n *(1+x))
assert Q(1,12)-Q(10,121) == Q(1,1452)

def M(a,b,t):
    return a*a*b*b / (a*a*cos(t)**2+b*b*sin(t)**2)**1.5

for a,b in ((2,1),(1,1),(1,2),(6378,6357)):
    for u in range(0,91):
        z=radians(u)
        phi=atan2(a*sin(z),b*cos(z))
        computed=(b*b*cos(z)**2+a*a*sin(z)**2)**1.5/(a*b)
        assert isclose(M(a,b,phi),computed,rel_tol=5e-15)
    assert isclose(M(a,b,0),b*b/a) and isclose(M(a,b,radians(90)),a*a/b)
    assert isclose(M(a,b,radians(90))/M(a,b,0),(a/b)**3)
    values=[M(a,b,radians(x)) for x in range(0,91)]
    for p,q in zip(values,values[1:]):
        assert (q>p if a>b else q<p) if a!=b else isclose(p,q)
for n in range(2,20):
    assert Q(1,10**n) < Q(1,10**(n-1))
print('Exact geometric remainders, reciprocal example, and tested ellipsoid identities verified.')
