"""Reproduce the assignment counterexample and selected moment identities."""
from fractions import Fraction as F
from itertools import combinations, permutations
from math import gcd, comb, pi, cos, sin
import numpy as np

X = [(-4,-4),(0,3),(1,-2),(4,-4)]
Z = [(-3,2),(2,2),(0,0),(2,-4)]
Y = [tuple(F(a+b,2) for a,b in zip(x,z)) for x,z in zip(X,Z)]
P = list(permutations(range(4)))
pairs = list(combinations(range(4),2))
def projection(p,v):
    return sum(a*b for a,b in zip(p,v))
def cost(x,y,p):
    return sum((a-b)**2 for i,j in enumerate(p) for a,b in zip(x[i],y[j]))/F(4)
def allowed(x,y,p,v):
    a=[projection(t,v) for t in x]
    b=[projection(y[j],v) for j in p]
    return all((a[i]-a[j])*(b[i]-b[j])>=0 for i,j in pairs)
def primitive(u,v):
    g=gcd(u,v); u,v=u//g,v//g
    return (-u,-v) if u<0 or (u==0 and v<0) else (u,v)
axes={primitive(b-d,c-a) for C in (X,Z) for ((a,b),(c,d)) in combinations(C,2)}
# A cell's compatible permutations survive at its endpoints by the weak
# no-crossing condition. Testing every boundary thus covers open cells too.
assert len(axes)==10
good={cost(X,Z,p) for p in P if any(allowed(X,Z,p,v) for v in axes)}
assert good=={F(s,4) for s in (63,67,73,79,91,95,105,131,135)}
for C,D,v in ((X,Y,(2,-1)), (Y,Z,(3,1))):
    assert allowed(C,D,P[0],v)
    assert cost(C,D,P[0])==min(cost(C,D,p) for p in P)==F(51,16)
assert min(good)>4*F(51,16)
print("3 x 24 assignments; all 10 critical lines and ties covered; minima 51/16, 51/16, 63/4")

# Exact beta moments for p=2 and p=4, and their k-monotonicity.
moment_cases=0
for d in range(1,17):
    previous=(F(0),F(0))
    for k in range(1,d+1):
        m2=F(k,d)
        m4=F(k*(k+2),d*(d+2))
        # expand sum of the squared frame coordinates, using sphere symmetry
        assert m4==F(3*k+2*comb(k,2),d*(d+2))
        assert previous[0]<m2<=1 and previous[1]<m4<=1
        assert m2*m2<=m4<=m2
        previous=(m2,m4)
        moment_cases+=1
    assert previous==(1,1)
print(f"{moment_cases} exact dimension pairs for p=2,4")

# Two-dimensional rank-deficient/isotropic Gaussian slice formula and
# the exact translation scaling (periodic quadrature, independently evaluated).
angles=2*pi*np.arange(4096)/4096
U=np.column_stack((np.cos(angles),np.sin(angles)))
assert np.allclose(U.T@U/len(U), np.eye(2)/2, atol=2e-15)
assert abs(np.mean((U@np.array([3.,4.]))**2)-12.5)<1e-12
v=np.array([cos(.41),sin(.41)])
C=4*np.outer(v,v)
s=np.sqrt(np.maximum(0.,np.einsum("ni,ij,nj->n",U,C,U)))
# rank-one covariance vs a Dirac measure
assert abs(np.mean(s*s)-2)<1e-12
# Isotropic exact expression and eigenvector criterion for noncommuting covariances
def sqrtm(M):
    lam,Q=np.linalg.eigh(M)
    return (Q*np.sqrt(lam))@Q.T
def cov(M):
    return M@M.T+np.eye(2)*.5
rng=np.random.default_rng(122)
tested=0
for _ in range(96):
    C0,C1=[cov(rng.normal(size=(2,2))) for _ in range(2)]
    assert np.linalg.norm(C0@C1-C1@C0)>1e-10
    S=sqrtm(C0); inv=np.linalg.inv(S)
    B=sqrtm(S@C1@S); A=inv@B@inv
    assert np.allclose(A@C0@A,C1,atol=1e-11)
    l,Q=np.linalg.eigh(A)
    c=np.trace((np.eye(2)-A)@C0@(np.eye(2)-A))
    assert abs(c-np.trace(C0+C1-2*B))<1e-10
    for i in range(2):
        t=Q[:,i]
        assert l[i]>0 and abs(t@C1@t-l[i]**2*(t@C0@t))<1e-10
    a,b=(np.sqrt(np.einsum("ni,ij,nj->n",U,i,U)) for i in (C0,C1))
    assert np.mean((a-b)**2)<=c/2+1e-12
    tested+=1
print(f"{tested} noncommuting Gaussian covariance pairs, including projected eigenvector criterion; translation and degenerate rank-one slices checked")
