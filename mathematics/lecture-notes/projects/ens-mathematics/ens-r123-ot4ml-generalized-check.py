"""Finite verification of formulas, not a substitute for the lecture proofs."""
from fractions import Fraction as F
from itertools import permutations
import numpy as np

def fixed_cost(R,t,x,y,w):
    z=x@R.T+t-y
    return np.sum(w*np.sum(z*z,axis=1))
def mk_rotation(theta):
    c,s=np.cos(theta),np.sin(theta)
    return np.array([[c,-s],[s,c]])

rng=np.random.default_rng(123)
ncase=0
for reflected in (False, True):
    for i in range(60):
        x=rng.normal(size=(8,2))
        w=rng.uniform(.5,1.5,size=8); w/=w.sum()
        R0=mk_rotation(rng.uniform(-np.pi,np.pi))
        if reflected:
            R0=R0@np.diag([1,-1])
        y=x@R0.T+rng.normal(size=2)+.03*rng.normal(size=(8,2))
        xm,ym=w@x,w@y
        M=(y-ym).T@(w[:,None]*(x-xm))
        U,s,Vt=np.linalg.svd(M)
        R=U@Vt; Y=U@np.diag([1,np.linalg.det(R)])@Vt
        assert np.linalg.det(Y)>.999999
        a=fixed_cost(R,ym-R@xm,x,y,w)
        b=fixed_cost(Y,ym-Y@xm,x,y,w)
        assert np.isclose(b-a,4*s[-1] if reflected else 0,atol=1e-10)
        # Independent 2D proper-rotation trace maximum.
        best=np.sqrt((M[0,0]+M[1,1])**2+(M[1,0]-M[0,1])**2)
        assert np.isclose(np.trace(Y.T@M),best,atol=1e-12)
        ncase+=1
print(f"{ncase} fixed-coupling rigid updates; proper rotation independently verified in 2D")

pcacases=0
for n in range(3,18):
    for d in range(2,8):
        z=rng.normal(size=(n,d)); z-=z.mean(axis=0)
        G=z@z.T/n; C=z.T@z/n
        lam,Q=np.linalg.eigh(G)
        use=lam>1e-9; lam=lam[use]
        e=(z.T@Q[:,use])/np.sqrt(n*lam)
        assert np.allclose(e.T@e,np.eye(len(lam)),atol=1e-10)
        assert np.allclose(C@e,e*lam,atol=1e-10)
        assert np.allclose(e@((z@e).T),z.T,atol=1e-10)
        pcacases+=1
print(f"{pcacases} normalized Gram / covariance cases; reconstruction at full positive rank")

kc=0
for d in range(1,15):
    for k in range(1,d+1):
        v=tuple(F(1,d) for _ in range(d))
        assert sum(v)==1 and sum(v[:k])==F(k,d)
        # The sum is also trace(P)/d for every rank-k projection.
        w=sorted((F(t*t,16) for t in range(1,d+1)),reverse=True)
        assert F(k,d)*sum(w) <= sum(w[:k]) <= sum(w)
        kc+=1
print(f"{kc} exact Ky Fan dimension pairs")

ts=[F(i,12) for i in range(13)]
checks=0
for i,r in enumerate(ts):
    for t in ts[i:]:
        for p in (1,2,3,4):
            raw=sum(F(1,2)*abs(y-x)**p for x,y in [(2*r,2*t),(2-2*r,2-2*t)])
            assert raw==(2*(t-r))**p
            checks+=1
print(f"{checks} exact conditional constant-speed identities")
