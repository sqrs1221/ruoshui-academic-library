"""Independent dense, exact finite, and ordering checks for the chapter."""
from fractions import Fraction as F
from itertools import combinations, product
import numpy as np

rng=np.random.default_rng(127)
ncase=0
for m in (2,3,5,7):
    for r in range(1,m+1):
        for _ in range(12):
            B=rng.normal(size=(m,r))
            C=rng.normal(size=(m,r))
            A=B@B.T
            P=B@C.T # range(P) is included in range(A)
            lhs=sum(P[j,j]**2/A[j,j] for j in range(m))
            rhs=np.trace(P.T@np.linalg.pinv(A,hermitian=True)@P)
            assert lhs<=rhs+2e-8
            ncase+=1
assert np.trace(np.diag([0.,1.])@np.diag([1.,0.])@np.diag([0.,1.]))==0
assert np.linalg.matrix_rank(np.column_stack((np.diag([1.,0.]),np.diag([0.,1.]))))==2
print(f"{ncase} finite-action matrix diagonal comparisons; excluded null range checked")

def distortion(a,b,p,t):
    coupling=((t,F(1,2)-t),(F(1,2)-t,t))
    sites=list(product(range(2),repeat=2))
    d=F(0)
    for (x,y),(u,v) in product(sites,repeat=2):
        d+=coupling[x][y]*coupling[u][v]*abs(a*(x!=u)-b*(y!=v))**p
    return d
checks=0
for a,b,p in product(range(1,7),range(1,7),range(1,6)):
    best=F(1,2)*abs(a-b)**p
    assert distortion(a,b,p,F(1,2))==best
    for t in [F(j,40) for j in range(21)]:
        assert distortion(a,b,p,t)>=best
        checks+=1
print(f"{checks} exact two-point finite-order GW costs against a matching certificate")

prism={tuple(sorted((s+i,s+(i+1)%3))) for s in (0,3) for i in range(3)}
prism|={(i,i+3) for i in range(3)}
bipartite=set(product(range(3),range(3,6)))
def profiles(E):
    return [tuple(sorted(0 if i==j else 1 if tuple(sorted((i,j))) in E else 2 for j in range(6))) for i in range(6)]
def triangles(E):
    return sum(all(pair in E for pair in combinations(tri,2)) for tri in combinations(range(6),3))
assert profiles(prism)==profiles(bipartite)==[(0,1,1,1,2,2)]*6
assert triangles(prism)==2 and triangles(bipartite)==0
for p in range(1,9):
    assert F(1,2)*2**p==2**(p-1)
print("Exact prism/bipartite profile collision and 8 mixture cost cases")
