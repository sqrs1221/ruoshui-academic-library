"""Selected dynamic-OT normalization and boundary regression checks."""
from fractions import Fraction as F
import itertools
import sympy as s

# E1/t + E2/(1-t) minimized at t=L1/(L1+L2).
for a,b in itertools.product(range(1,16),repeat=2):
    t=F(a,a+b)
    val=a*a/t+b*b/(1-t)
    assert val==(a+b)**2
    assert -a*a/t**2+b*b/(1-t)**2==0

# For a smooth Gaussian path with affine mean and linearly varying std,
# drift variance plus diffusion expansion agrees with current velocity action.
t=s.symbols('t', real=True)
for a,b,m,D in [(1,2,3,1),(2,1,0,3),(1,1,5,4),(4,5,-1,2),(5,4,2,3)]:
    std=a+(b-a)*t
    k=b-a
    # rho is Normal(mt,std**2): u=m+k*(x-mt)/std, grad log rho=-(x-mt)/std**2.
    kinetic=s.Rational(1,2)*(m*m+(k-s.Rational(D,2)/std)**2)
    rhs=s.Rational(1,2)*(m*m+k*k)+s.Rational(D*D,8)/std**2-s.Rational(D,2)*k/std
    assert s.simplify(kinetic-rhs)==0
    integrated=s.Rational(1,2)*(m*m+k*k)+s.Rational(D*D,8*a*b)-s.Rational(D,2)*s.log(s.Rational(b,a))
    assert s.simplify(s.integrate(rhs,(t,0,1))-integrated)==0

# Quadratic perspective with full normalization. Solve primal scalar prox, then
# verify stationarity in both coordinates, or polar condition at the cone vertex.
# Choose r, v, tau first and reconstruct the input, so the minimizer is exact.
for r,v,tau in itertools.product(range(1,8),range(-4,5),range(1,5)):
    r=s.Rational(r); v=s.Rational(v); tau=s.Rational(tau); m=r*v
    u=r-tau*v*v; w=(r+2*tau)*v
    assert m-w+2*tau*m/r==0 and r-u-tau*m*m/(r*r)==0
    assert (r-u)*(r+2*tau)**2==tau*w*w
for u,w,tau in [(-1,0,1),(-1,2,2),(-3,-3,2),(0,0,1)]:
    assert F(u)+F(w*w,4*tau)<=0
    for r,m in itertools.product(range(1,6),range(-5,6)):
        gap=(F((r-u)**2+(m-w)**2-u*u-w*w,2)+F(tau*m*m,r))
        assert gap>=0

# Eulerian conditional-mean covariance bound for two colliding velocities.
for a,b,n in itertools.product(range(-4,5),range(-4,5),range(1,8)):
    p=F(n,8)
    assert p*a*a+(1-p)*b*b-(p*a+(1-p)*b)**2==p*(1-p)*(a-b)**2
print('225 action compression cases; 10 Gaussian current-velocity identities; 252 prox stationary cases; 220 cone comparisons; 567 conditional variance identities.')
