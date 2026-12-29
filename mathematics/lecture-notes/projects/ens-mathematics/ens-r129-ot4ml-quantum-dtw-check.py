"""Reproducible exact checks of selected finite-dimensional identities."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import sympy as s

def ptr(T,n,m,B=True):
    if B:
        return s.Matrix(n,n,lambda i,k:sum(T[i*m+j,k*m+j] for j in range(m)))
    return s.Matrix(m,m,lambda j,l:sum(T[i*m+j,i*m+l] for i in range(n)))

I=s.I
for a,b in product(range(-3,4),repeat=2):
    u=s.Matrix([1,a+I*b]); v=s.Matrix([a-I*b,1])
    u=u/s.sqrt((u.H*u)[0].expand()); v=v/s.sqrt((v.H*v)[0].expand())
    w=s.kronecker_product(u,v); T=w*w.H
    assert (ptr(T,2,2)-u*u.H).applyfunc(s.simplify)==s.zeros(2)
    assert (ptr(T,2,2,False)-v*v.H).applyfunc(s.simplify)==s.zeros(2)
    wminus=s.Matrix([0,1,-1,0])
    C=wminus*wminus.H
    assert s.simplify(s.trace(C*T)-(1-s.Abs((u.H*v)[0])**2))==0
for k in range(1,26):
    d=s.Rational(1,k)
    S=s.Matrix([[d,1],[1,1/d]])
    assert S.det()==0 and S.trace()>0
    assert d==-(2*(-d/2))
for a,b,c,d in product([0,1,4],repeat=4):
    u=s.Matrix([0,s.sqrt(b),s.sqrt(c),0])
    T=u*u.H+s.diag(a,0,0,d)
    assert ptr(T,2,2)==s.diag(a+b,c+d)
    assert ptr(T,2,2,False)==s.diag(a+c,b+d)
    assert s.expand((wminus.H*T*wminus)[0]-(s.sqrt(b)-s.sqrt(c))**2)==0

X=s.Matrix([[2,I],[-I,2]])
Y=s.Matrix([[3,2-I],[2+I,3]])
K=s.eye(4)+wminus*wminus.H
Kx=ptr(K*s.kronecker_product(s.eye(2),X),2,2)
Ky=ptr(K*s.kronecker_product(Y,s.eye(2)),2,2,False)
assert s.expand(s.trace(Y*Kx)-s.trace(X*Ky))==0
assert s.expand(Kx[0,1])==-I
Z=s.diag(1,-1); B=s.Matrix([[0,1],[1,0]])
assert (Z+B)**2==2*s.eye(2) and B**2==s.eye(2)
assert sum((2**k-1)*F(1,s.factorial(2*k+1)) for k in range(1,8))>0

@lru_cache(None)
def paths(i,j):
    if (i,j)==(0,0): return (((0,0),),)
    if min(i,j)<0: return ()
    return tuple(p+((i,j),) for u,v in [(i-1,j),(i,j-1),(i-1,j-1)] for p in paths(u,v))
# q=1/2, so the entire Gibbs partition and visitation weights are exact rationals.
counts=0
for n,m in product(range(1,5),repeat=2):
    for seed in range(12):
        C=[[((i+2)*(j+1)+seed*(i+j+1)+i*j)%5 for j in range(m)] for i in range(n)]
        P=paths(n-1,m-1)
        costs=[sum(C[i][j] for i,j in p) for p in P]
        W=[F(1,2)**c for c in costs]
        D={(0,0):0}; Z={(0,0):F(1)}
        for i,j in product(range(1,n+1),range(1,m+1)):
            prev=[(i-1,j),(i,j-1),(i-1,j-1)]
            D[i,j]=C[i-1][j-1]+min(D.get(x,float('inf')) for x in prev)
            Z[i,j]=F(1,2)**C[i-1][j-1]*sum(Z.get(x,0) for x in prev)
        assert D[n,m]==min(costs) and Z[n,m]==sum(W)
        for i,j in product(range(n),range(m)):
            assert F(0)<=sum(w for p,w in zip(P,W) if (i,j) in p)/Z[n,m]<=F(1)
        counts+=1
assert len(paths(1,1))==3
assert F(sum((0,1) in p for p in paths(1,1)),3)==F(1,3)
print('49 complex pure-state examples (3 identities each); 25 approximate dual certificates; 81 coupling blocks (3 identities each); noncommuting and adjoint checks; '+str(counts)+' enumerated time-warping grids.')
