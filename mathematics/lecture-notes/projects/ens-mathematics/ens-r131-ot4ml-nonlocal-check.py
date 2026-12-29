"""Exact normalization regressions for the chapter 14 continuation."""
from fractions import Fraction as F
import itertools
import sympy as s

# For an antisymmetric flux on an edge x--y both orientations contribute,
# and the prefactor 1/2 counts a physical jump exactly once.
for u,v,j in itertools.product(range(-5,6),repeat=3):
    assert F((v-u)*j+(u-v)*(-j),2)==(v-u)*j

# Reversible Markov generator: detailed balance times log-mean chain
# identity yields the forward equation. Use θ times log-difference
# directly as the exact density difference, and compare to Q^T p.
for u,v,h in itertools.product(range(1,9),range(1,8),range(1,5)):
    pi0,pi1=F(u,u+v),F(v,u+v)
    rate01,rate10=F(h,u),F(h,v)
    cond=pi0*rate01
    assert cond==pi1*rate10
    rho0,rho1=F(2,5)/pi0,F(3,5)/pi1
    f=cond*(rho0-rho1)
    assert -f==-F(2,5)*rate01+F(3,5)*rate10

# Pure reaction paths: mass is square radius. Cancel rho analytically;
# arbitrary positive endpoints and positive reaction scales.
t=s.symbols('t', real=True)
for r0,r1,k in itertools.product(range(1,6),range(1,6),[F(1,2),F(2,3),F(3,2)]):
    r=r0+(r1-r0)*t
    a=r*r
    assert s.cancel(s.Rational(k)**2*s.diff(a,t)**2/a)==4*s.Rational(k)**2*(r1-r0)**2
# Chord projected energy for below-cutoff angle 0<φ<π/2, compare
# radial/angle metric in rectangular coordinates at rational points.
for r0,r1,t0 in itertools.product(range(1,6),range(1,6),[F(0),F(1,3),F(1)]):
    X=F(r0)*(1-t0)+F(3*r1,5)*t0; Y=F(4*r1,5)*t0
    U=F(3*r1,5)-r0; V=F(4*r1,5)
    assert ((X*U+Y*V)**2+(X*V-Y*U)**2)/(X*X+Y*Y)==r0*r0+r1*r1-F(6*r0*r1,5)

# For a varying coefficient quadratic congestion potential, verify the
# planner integrand's derivatives and the Fenchel equality.
rho,j,q,w,c=s.symbols('rho j q w c', positive=True)
Fplan=j*j/(2*rho)+c*rho*rho/2
assert s.diff(Fplan,j)==j/rho
assert s.diff(Fplan,rho)==-j*j/(2*rho*rho)+c*rho
assert s.simplify((w*w/2+w*q+q*q/2).subs(w,-q))==0
print('1331 antisymmetric edge checks; 224 reversible-chain flux checks; 75 radial checks; 75 chord energy checks; 3 planning identities.')
