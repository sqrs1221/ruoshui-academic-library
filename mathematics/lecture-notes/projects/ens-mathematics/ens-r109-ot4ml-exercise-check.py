"""Exact finite checks and separate numerical matrix checks for the translated sheets."""
from fractions import Fraction as F
from itertools import permutations, product
import numpy as np
import sympy as S

checks=0
def check(statement):
    global checks
    assert bool(statement)
    checks+=1

C=((2,1,3),(3,2,2),(4,3,1))
costs=[sum(C[i][j] for i,j in enumerate(p)) for p in permutations(range(3))]
check(costs==[5,7,5,7,9,9])
check(costs.count(min(costs))==2)

def monotone(a,b):
    A=[F(0)]
    B=[F(0)]
    for x in a:A.append(A[-1]+x)
    for x in b:B.append(B[-1]+x)
    return [[max(0,min(A[i+1],B[j+1])-max(A[i],B[j])) for j in range(len(b))] for i in range(len(a))]

check(monotone([F(11,10),F(4,5),F(11,10)],[1,1,1])==[[1,F(1,10),0],[0,F(4,5),0],[0,F(1,10),1]])
for k in range(-20,21):
    e=F(k,20)
    P=[[1,e],[0,1-e]] if e>=0 else [[1+e,0],[-e,1]]
    check(monotone([1+e,1-e],[1,1])==P)
for k,l in product(range(-20,21),range(1,21)):
    e,h=F(k,20),F(l,20)
    if 1-e-h<0:continue
    if e>=0:
        P=[[1,e,0],[0,1-e,e+h],[0,0,1-e-h]]
    elif e+h>=0:
        P=[[1+e,0,0],[-e,1,e+h],[0,0,1-e-h]]
    else:
        P=[[1+e,0,0],[-e,1+e+h,0],[0,-e-h,1]]
    check(monotone([1+e,1+h,1-e-h],[1,1,1])==P)
# D5: Hall's subset test compared with all permutations on every 3×3 allowed mask.
for mask in range(1<<9):
    E={(i,j) for i,j in product(range(3),repeat=2) if mask>>(3*i+j)&1}
    allowed=any(all((i,j) in E for i,j in enumerate(p)) for p in permutations(range(3)))
    hall=all(len({j for i,j in E if s>>i&1})>=s.bit_count() for s in range(8))
    check(allowed==hall)

x,y,h=S.symbols('x y h', positive=True)
I=S.integrate
check(F(2,3)*I(x*x/4,(x,0,F(1,2)))+F(4,3)*I(F(1,16),(x,F(1,2),F(3,4)))+F(4,3)*I((1-x)**2,(x,F(3,4),1))==F(5,144))
check(I((x-S.sqrt(x))**2,(x,0,1))==F(1,30))
check(I(1/(2*S.sqrt(y)),(y,0,1))==1)
check(2*I((1-x)**2/2,(x,0,1))==F(1,3))
check(S.simplify((I(x*x,(x,0,h/2))+I((x-h)**2,(x,h/2,h)))/h)==h*h/12)
# C4 finite mass matching for nonconstant positive tolls.
a=np.array([5,0,4,1],dtype=int)
b=np.array([1,4,1,4],dtype=int)
m=np.array([1,2,3,5],dtype=int)
mu=np.minimum(a,b);r=int(sum(a-mu));P=[[F(int((a-mu)[i]*(b-mu)[j]),r)+(int(mu[i]) if i==j else 0) for j in range(4)] for i in range(4)]
check([sum(z) for z in P]==list(a))
check([sum(P[i][j] for i in range(4)) for j in range(4)]==list(b))
check(sum(P[i][j]*int(m[i]+m[j]) for i,j in product(range(4),repeat=2) if i!=j)==sum(m*abs(a-b)))
print(checks,'exact finite checks')

def sqrtm(A, inverse=False):
    L,U=np.linalg.eigh(A)
    return (U*(L**(-.5 if inverse else .5)))@U.T

rng=np.random.default_rng(109)
nchecks=0
for dim in [2,3,5]:
    for _ in range(30):
        X=rng.normal(size=(dim,dim)); Z=rng.normal(size=(dim,dim))
        A=X@X.T+np.eye(dim);B=Z@Z.T+np.eye(dim)
        Ah=sqrtm(A);Bh=sqrtm(B);Ai=sqrtm(A,True);Q=Bh@Ah
        first=sqrtm(Q.T@Q);other=sqrtm(Q@Q.T)
        T=Ai@first@Ai
        assert np.allclose(T@A@T.T,B,rtol=2e-12,atol=2e-12)
        assert np.isclose(np.trace(first),np.trace(other),rtol=2e-12,atol=2e-12)
        assert np.isclose(np.trace(A@T),np.linalg.svd(Q,compute_uv=False).sum(),rtol=2e-12,atol=2e-12)
        nchecks+=3
print(nchecks,'floating-point matrix checks')
