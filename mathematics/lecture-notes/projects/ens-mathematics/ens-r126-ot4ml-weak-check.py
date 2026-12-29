"""Finite cross-checks of weak OT formulas and the examples in the translation."""
from fractions import Fraction as F
from itertools import product
import numpy as np

def rows(P):
    return [sum(row) for row in P]
def cols(P):
    return rows(list(zip(*P)))
def bary(P,y):
    return [sum(p*z for p,z in zip(row,y))/sum(row) for row in P]
def schw(x,y,P):
    return sum(P[i][j]*(a-b)**2 for i,a in enumerate(x) for j,b in enumerate(y))
def weak(x,y,P):
    return sum(a*(s-b)**2 for a,s,b in zip(rows(P),x,bary(P,y)))
def plus(P,Q,t):
    return [[(1-t)*p+t*q for p,q in zip(r,s)] for r,s in zip(P,Q)]
def row_plan(t):
    return [[t,F(1,2)-t],[F(1,2)-t,t]]

checks=0
grid=[F(k,32) for k in range(17)]
for xx,yy in product(range(1,6),repeat=2):
    x=(-F(xx), F(xx)); y=(-F(yy),F(yy))
    for i,j in product(grid,repeat=2):
        P,Q=row_plan(i),row_plan(j)
        b=bary(P,y); d=bary(Q,y)
        residual=sum(P[k][l]*(y[l]-b[k])**2 for k,l in product(range(2),repeat=2))
        assert schw(x,y,P)==weak(x,y,P)+residual
        t=F(1,3)
        slope=sum(2*(x[k]-b[k])*(x[k]-y[l])*(Q[k][l]-P[k][l])
                  for k,l in product(range(2),repeat=2))
        rest=sum(a*(z-v)**2 for a,z,v in zip(rows(P),d,b))
        assert weak(x,y,plus(P,Q,t))==weak(x,y,P)+t*slope+t*t*rest
        checks+=1
print(f"{checks} exact conditional-variance and directional-expansion comparisons")

assert weak((-1,1),(-2,2),row_plan(F(3,8)))==0
assert weak((-2,2),(-1,1),row_plan(F(1,2)))==1
for a in [F(k,30) for k in range(11)]:
    S=[[F(1,2)*m for m in row] for row in
       ([a,F(2,3)-2*a,a+F(1,3)],[F(2,3)-a,2*a,F(1,3)-a])]
    assert min(min(row) for row in S)>=0 and cols(S)==[F(1,3)]*3
    assert rows(S)==[F(1,2)]*2 and bary(S,(-3,0,3))==[1,-1]
for m in [F(k,32) for k in range(-32,33)]:
    assert (3-m)**2+6*m==9+m*m
print("11 distinct martingale plans; 65 exact linear weak-dual test values")
rng=np.random.default_rng(126)
for _ in range(64):
    a,b=rng.normal(size=(2,3,2))
    S0=a@a.T; diff=b@b.T; S1=S0+diff
    assert np.min(np.linalg.eigvalsh(S1-S0))>-1e-10
    # For each u, projected convex truncations rise to the target square.
    u=rng.normal(size=3); z=rng.normal()
    vals=[z*z-max(abs(z)-r,0)**2 for r in (.1,.5,1.,2.,4.,8.,20.)]
    assert all(0<=x<=y<=z*z+1e-12 for x,y in zip(vals,vals[1:]))
    assert u@S0@u<=u@S1@u+1e-10
print("64 rank-deficient Gaussian increment / truncated-square checks")
