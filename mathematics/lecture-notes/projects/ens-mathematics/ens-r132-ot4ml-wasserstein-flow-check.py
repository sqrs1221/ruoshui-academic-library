"""Exact regressions for selected Wasserstein gradient flow constants."""
from fractions import Fraction as F
from itertools import product
import sympy as s

# Euclidean proximal movement for kinetic penalties plus quadratic energy.
for x,tau,a in product(range(-8,9),[F(1,10),F(1,2),F(1),F(3,2)],range(1,9)):
    y=x/(1+tau*a)
    assert (y-x)/tau+a*y==0
    assert a*y*y/2+(y-x)**2/(2*tau)<=F(a*x*x,2)

# Discrete optimal couplings of antipodal two-point measures.
def energy(x,y):
    return min(sum((a-sign*b)**2 for a,b in zip(x,y)) for sign in (1,-1))/2
b=(F(1,2),F(1,2))
assert [energy((1-t,-t),b) for t in (F(0),F(1,2),F(1))]==[F(1,4),F(1,2),F(1,4)]
for i in range(1,101):
    r=F(2*i,17); t=F(1,i+1)
    assert (r*r/2-((1-t)*r)**2/2)/(t*r)==r*(1-t/2)

# Variance: independent-pair formula and tangent slope normalization.
for x,y,z in product(range(-4,5), repeat=3):
    seq=(x,y,z); mean=F(sum(seq),3)
    v=sum((u-mean)**2 for u in seq)/3
    pair=F(sum((u-w)**2 for u,w in product(seq, repeat=2)),18)
    assert pair==v and sum((2*(u-mean))**2 for u in seq)/3==4*v

# Exact MLP amplitude and ResNet backward chain.
w,z,y,x0,x1=s.symbols('w z y x0 x1', real=True)
loss=(w*z-y)**2/2
assert s.diff(loss,w)==z*(w*z-y)
end=z*(1+x0/2)*(1+x1/2)
loss=(end-y)**2/2
assert s.expand(s.diff(loss,x0)-(end-y)*(1+x1/2)*z/2)==0
assert s.expand(s.diff(loss,x1)-(end-y)*(1+x0/2)*z/2)==0

# e^(1/2)<2: after the linear term, 1/n!<=1/2 for n>=2.
assert 1+F(1,2)+F(1,2)*F(1,2)<2
print('544 proximal identities and descent checks; 3 exact geodesic values; 100 descent quotients; 729 variance and slope checks; 3 learning derivatives; Gaussian curvature inequality.')
