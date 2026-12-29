from itertools import product
from math import prod
D=range(2)
f={(0,1):((1,2),(3,1)),(1,2):((2,4),(5,1)),(2,3):((3,1),(2,2)),(3,0):((4,2),(1,3))}
h=((1,3),(2,1),(2,3),(4,1))
bag0={(a,b,c):h[0][a]*h[1][b]*h[2][c]*f[0,1][a][b]*f[1,2][b][c] for a,b,c in product(D,repeat=3)}
bag1={(a,c,d):h[3][d]*f[2,3][c][d]*f[3,0][d][a] for a,c,d in product(D,repeat=3)}
ex={i:prod(h[s][i[s]] for s in range(4))*prod(v[i[r]][i[s]] for (r,s),v in f.items()) for i in product(D,repeat=4)}
for j in range(4):
 for k in D:
  ref=sum(v for i,v in ex.items() if i[j]==k)
  val=(sum(v*sum(bag1[a,c,d] for d in D) for (a,b,c),v in bag0.items() if (a,b,c)[j]==k) if j<3 else sum(v*sum(bag0[a,b,c] for b in D) for (a,c,d),v in bag1.items() if d==k))
  assert val==ref
print('four-cycle junction tree: 8/8 exact marginal entries')

from fractions import Fraction as F
from random import Random
import numpy as np

x=(F(0),F(2),F(5))
w=(F(1,2),F(1,3),F(1,6))
B=sum(a*b for a,b in zip(x,w))
assert B==F(3,2)
assert sum(w[i]*(x[i]-B)**2 for i in range(3))==F(13,4)
assert sum(w[i]*w[j]*(x[i]-x[j])**2 for i in range(3) for j in range(i+1,3))==F(13,4)

# Enumerate all capacity matrices on quarter-mass units. Compare all cuts
# against an independent one-parameter enumeration of the feasible plans.
def cuts(a,b,U):
    for I in product(range(2),repeat=2):
        for J in product(range(2),repeat=2):
            A=sum(I[i]*a[i] for i in range(2))
            B=sum(J[j]*b[j] for j in range(2))
            if A+B-4>sum(I[i]*J[j]*U[2*i+j] for i,j in product(range(2),repeat=2)):
                return False
    return True
def brute(a,b,U):
    for p in range(5):
        P=(p,a[0]-p,b[0]-p,4-a[0]-b[0]+p)
        if all(0<=x<=y for x,y in zip(P,U)):
            return True
    return False
cut_count=0
for i,j in product(range(5),repeat=2):
    a=(i,4-i);b=(j,4-j)
    for U in product(range(5),repeat=4):
        assert cuts(a,b,U)==brute(a,b,U)
        cut_count+=1
print(f"{cut_count} exact quarter-mass cut feasibility comparisons")

rng=np.random.default_rng(125)
for _ in range(96):
    Q=rng.integers(1,12,size=(5,3)).astype(float)
    R=rng.integers(1,12,size=(6,3)).astype(float)
    g=rng.dirichlet((1,1,1))
    Q*=g/Q.sum(axis=0);R*=g/R.sum(axis=0)
    P=(Q/g)@R.T
    assert np.allclose(P.sum(axis=0),R.sum(axis=1))
    assert np.allclose(P.sum(axis=1),Q.sum(axis=1))
    assert np.linalg.matrix_rank(P)<=3

# Equal 2x2 marginals: c00=t and others zero. The entropic forward
# optimizer has diagonal entries p=(1/2)/(1+exp(t/(2 eps))).
def primal(t,eps,p):
    v=np.array([p,.5-p,.5-p,p])
    return t*p+eps*sum(v*np.log(v/.25))
for t in np.linspace(-2,2,37):
    eps=.6
    def opt(h):
        p=.5/(1+np.exp(h/(2*eps)))
        return primal(h,eps,p),p
    delta=1e-5
    slope=(opt(t+delta)[0]-opt(t-delta)[0])/(2*delta)
    assert abs(slope-opt(t)[1])<2e-10
    observed=.39
    val=primal(t,eps,observed)-opt(t)[0]
    assert val>=0
print("96 factored couplings and 37 entropic first-variation checks")
