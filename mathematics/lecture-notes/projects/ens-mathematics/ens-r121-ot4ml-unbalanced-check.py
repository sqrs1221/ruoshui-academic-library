"""Independent small-instance checks, not replacements for the proofs."""
from itertools import product
import math
import numpy as np

def sqr(a):
    vals, vecs=np.linalg.eigh(a)
    assert min(vals)>0
    return (vecs*np.sqrt(vals))@vecs.T

def ld(a):
    sign,value=np.linalg.slogdet(a)
    assert sign==1
    return value

def kl(x,y):
    return x*math.log(x/y)-x+y if x else y

# Noncommuting positive definite input matrices and independent objective calculation.
n_cov=0
for i,j,h in product(range(1,6),range(1,6),(.125,.5,1.,4.)):
    S0=np.array([[1+i/3,.22],[.22,2+j/5]])
    S1=np.array([[3+j/8,-.31],[-.31,1+i/6]])
    R0=np.linalg.inv(S0)+h*np.eye(2)
    R1=np.linalg.inv(S1)+h*np.eye(2)
    root=sqr(R1)
    q=np.linalg.inv(root)
    L=q@sqr(root@R0@root)@q
    P=np.linalg.inv(R0-h*L)
    Q=L@P@L
    assert np.allclose(L@R1@L,R0,atol=1e-12)
    assert np.allclose(np.linalg.inv(Q),R1-h*np.linalg.inv(L),atol=1e-12)
    B=np.trace(P+Q-2*sqr(sqr(P)@Q@sqr(P)))
    DL0=np.trace(np.linalg.solve(S0,P))-ld(P)+ld(S0)-2
    DL1=np.trace(np.linalg.solve(S1,Q))-ld(Q)+ld(S1)-2
    assert math.isclose(B+(DL0+DL1)/h,(ld(S0)+ld(S1)-ld(P)-ld(Q))/h,abs_tol=1e-11)
    n_cov+=1

mass=0
for a,b,d,tau,eps in product((.25,1.,2.),(.5,1.5,4.),(0.,1.,4.),(.5,1.),(.1,1.)):
    s=(a*b)**((tau+eps)/(2*tau+eps))*math.exp(-d/(2*tau+eps))
    f=lambda t:d*t+tau*(kl(t,a)+kl(t,b))+eps*kl(t,a*b)
    assert abs(d+tau*math.log(s/a)+tau*math.log(s/b)+eps*math.log(s/(a*b)))<1e-12
    assert f(s)<=min(f(0),f(.8*s),f(1.2*s))+1e-12
    w=tau/(tau+eps); K=a*b*math.exp(-d/eps)
    # Normalize the solved product u*K*v using the corresponding two first-order marginals.
    u=(a/s)**(tau/eps); v=(b/s)**(tau/eps)
    assert math.isclose(u*K*v,s,rel_tol=1e-11)
    assert math.isclose((a/(K*v))**w,u,rel_tol=1e-11)
    assert math.isclose((b/(K*u))**w,v,rel_tol=1e-11)
    mass+=1

for c,l in product(range(8),range(8)):
    vals=[c*t+l*(8-2*t) for t in range(5)]
    assert min(vals)==min(vals[0],vals[-1])
    if c==2*l:
        assert len(set(vals))==1
for a,b in product((0.,.25,1.,4.),repeat=2):
    r=math.sqrt(a*b)
    assert math.isclose(kl(r,a)+kl(r,b),(math.sqrt(a)-math.sqrt(b))**2)
print(f"{n_cov} noncommuting covariance checks, {mass} scalar stationary/scaling instances, "
      "64 exact partial-mass scenarios, and 16 local Hellinger cases.")
