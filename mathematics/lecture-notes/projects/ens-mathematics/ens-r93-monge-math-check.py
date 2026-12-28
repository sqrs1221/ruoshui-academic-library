"""Exact checks for the editorial example and degeneracy notes."""
from sympy import Matrix, symbols, sin, cos, sqrt, simplify, Rational, pi
t,z,r,u=symbols('t z r u',real=True)
checks={}
def eq(n,x):
 assert simplify(x)==0,(n,x)
 checks[n]=1
curve=Matrix([cos(t),sin(t),1+cos(t)/2])
eq('point on cylinder',curve[0]**2+curve[1]**2-1)
eq('point on section',curve[2]-1-curve[0]/2)
eq('nonzero curve tangent squared norm',curve.diff(t).dot(curve.diff(t))-(1+sin(t)**2/4))
ex=Matrix([1,0,Rational(1,2)]);ey=Matrix([0,1,0])
eq('orthogonal intrinsic axes',ex.dot(ey))
eq('intrinsic first semiaxis squared',ex.dot(ex)-Rational(5,4))
eq('intrinsic second semiaxis squared',ey.dot(ey)-1)
eq('intrinsic ellipse',((sqrt(5)*cos(t)/2)**2/Rational(5,4)+sin(t)**2)-1)
F=Matrix([cos(t),sin(t),z]); A=F.diff(t); B=F.diff(z)
eq('cylindrical metric ss',A.dot(A)-1)
eq('cylindrical metric sz',A.dot(B))
eq('cylindrical metric zz',B.dot(B)-1)
eq('expanded graph seam',curve[2].subs(t,0)-curve[2].subs(t,2*pi))
N=Matrix([2*cos(t),2*sin(t),0]); M=Matrix([Rational(-1,2),0,1]); T=curve.diff(t)
eq('intersection tangent lies in first plane',T.dot(N))
eq('intersection tangent lies in second plane',T.dot(M))
for i,x in enumerate(T-M.cross(N)/2):eq(f'tangent cross-product component {i}',x)
W=Matrix([Rational(3,5)*cos(t),Rational(3,5)*sin(t),Rational(4,5)])
W=W.subs(t,5*u/3)
K=r*W
eq('cone metric rr',K.diff(r).dot(K.diff(r))-1)
eq('cone metric rs',K.diff(r).dot(K.diff(u)))
eq('cone metric ss',K.diff(u).dot(K.diff(u))-r*r)
print(len(checks),'exact geometry checks passed')

# Additional exact fixtures for the two companion problems.
from fractions import Fraction as F
from itertools import product
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
A=(1,2,-7);B=(4,-2,5);v=sub(B,A)
assert A[:2]==(1,2)
assert B[:2]==(4,-2)
assert A[::2]==(1,-7)
assert B[::2]==(4,5)
assert dot(v,v)==169 and dot(v[:2],v[:2])==25 and dot(v[::2],v[::2])==153
O=(1,-2,3);n=(2,-1,2)
assert dot(O,n)==10 and dot(n,n)==9
def foot(d):return tuple(o+F(d-10,9)*c for o,c in zip(O,n))
H=foot(22)
assert H==(F(11,3),F(-10,3),F(17,3))
assert dot(H,n)==22 and dot(sub(H,O),sub(H,O))==16
for d in (-5,25):
 p=foot(d)
 assert dot(p,n)==d and dot(sub(p,O),sub(p,O))==25
w=(2,2,-1);Q=tuple(a+b for a,b in zip(H,w))
assert dot(w,n)==0 and dot(w,w)==9
assert dot(Q,n)==22 and dot(sub(Q,O),sub(Q,O))==25
assert not any(dot(u,u)==25 and dot(u,n)==12 for u in product(range(-5,6),repeat=3))
print("13 exact assertion executions passed (including 2 tangent case executions).")
