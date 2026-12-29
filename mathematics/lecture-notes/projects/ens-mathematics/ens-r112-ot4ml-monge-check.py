"""Selected exact and numerical checks for the ch. 2 revision, not theorem proofs."""
from fractions import Fraction as F
from itertools import product
import numpy as np
import sympy as s

x,e=s.symbols('x e',real=True)
w=x*(1-x)
assert s.diff(w,x)==1-2*x
assert w.subs(x,0)==w.subs(x,1)==0
assert s.expand((x+e*w)+e*((x+e*w)**2-(x+e*w))-x).coeff(e,1)==0
assert s.integrate(w*w,(x,0,1))==s.Rational(1,30)
exact=4
# Cross-check both ways to obtain the 2×2 Bures and Fisher–Rao invariants.
# Drop the common 1/sqrt(2) scale until constructing the matrix products.
l=s.symbols('l',real=True)
rng=np.random.default_rng(112)
for _ in range(64):
    u,v,up,vp=map(int,rng.integers(-7,8,size=4));t=abs(u)+abs(v)+1;tp=abs(up)+abs(vp)+2
    A=s.Matrix([[t+u,v],[v,t-u]])
    B=s.Matrix([[tp+up,vp],[vp,tp-up]])
    dz=t*t-u*u-v*v;dp=tp*tp-up*up-vp*vp
    eu=t*tp+u*up+v*vp;lo=t*tp-u*up-v*vp
    assert A.det()==dz and B.det()==dp
    assert s.trace(A*B)==2*eu
    assert s.expand((B-l*A).det())==dz*l*l-2*lo*l+dp
    exact+=4
# Repeated-site signed masses: aggregate before applying total variation.
D={}
for z,m in [(0,F(1,3)),(0,F(-1,3)),(1,F(2,3)),(1,F(-1,3)),(2,F(-1,3))]:
    D[z]=D.get(z,F(0))+m
assert sum(map(abs,D.values()))==F(2,3)
exact+=1
print(exact,'exact identity checks')
def rt(M,inverse=False):
    w,U=np.linalg.eigh(M)
    return (U*(w**(-.5 if inverse else .5)))@U.T
num=0
for d in [2,3,5]:
    for _ in range(25):
        X=rng.normal(size=(d,d));Y=rng.normal(size=(d,d))
        A=X@X.T+np.eye(d);B=Y@Y.T+np.eye(d)
        h=rt(A);hi=rt(A,True);Q=rt(h@B@h);T=hi@Q@hi
        assert np.allclose(T@A@T,B,rtol=2e-12,atol=2e-12)
        assert np.isclose(np.trace(A+B)-2*np.trace(Q),
                          np.trace((np.eye(d)-T)@A@(np.eye(d)-T)),atol=2e-12)
        num+=2
for eps in [-.4,-.2,-.1,.1,.2,.4]:
    u=np.linspace(0,1,257)
    # stable smaller root of eps*y^2+(1-eps)*y=u, also continuous in eps
    y=2*u/(1-eps+np.sqrt((1-eps)**2+4*eps*u))
    assert np.allclose(y+eps*(y*y-y),u,atol=3e-15)
    assert all(np.diff(y)>=0) and abs(y[-1]-1)<1e-14
    num+=2
print(num,'finite numerical comparisons')
