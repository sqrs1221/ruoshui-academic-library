"""Targeted exact checks for Ms 208, fourth fascicle; not full-text proof."""
import sympy as s
x=s.symbols('x', nonzero=True, real=True)
y,p=s.symbols('y p',real=True)
a,b,c,k,r,m=s.symbols('a b c k r m',real=True)
count=0
def eq(u,v=0):
    global count
    z=u-v
    if isinstance(z,s.MatrixBase):
        assert all(s.simplify(t)==0 for t in z),(u,v)
    else:
        assert s.simplify(z)==0,(u,v)
    count+=1
# Separation, missing constant solutions, and Clairaut envelope.
f=1/(1+k*s.exp(-x))
eq(s.diff(f,x),f*(1-f))
for f0 in (0,1): eq(f0*(1-f0))
for g in (c*x+c*c,-x*x/4): eq(g,x*s.diff(g,x)+s.diff(g,x)**2)
eq(s.diff(y-c*x-c*c,c).subs(c,-x/2))
# Euler homogeneity; exact integrating factors conditional on nonzero domains.
for n in range(2,8):
    F=(x*x+y*y)**n
    eq(x*s.diff(F,x)+y*s.diff(F,y),2*n*F)
U=x*y; M=s.diff(U,x); N=s.diff(U,y)
for pow in (0,1,2,3,4):
    mu=U**pow
    eq(s.diff(mu*M,y),s.diff(mu*N,x))
# Repeated-root reduction and fixed initial values.
for n in (1,2,3,4,5):
    f=s.exp(r*x)*(x*x+a*x+b); g=f
    for _ in range(n): g=s.diff(g,x)-r*g
    eq(g,s.exp(r*x)*s.diff(x*x+a*x+b,x,n))
T=s.exp(2*x)*(2+x)
eq(s.diff(T,x,2)-4*s.diff(T,x)+4*T)
eq(T.subs(x,0),2);eq(s.diff(T,x).subs(x,0),5)
# Last scalar ODE, including zero-frequency limits.
for u in (s.cos(m*x),s.sin(m*x)):
    f=u/x
    eq(s.expand(s.diff(f,x,2)+2*s.diff(f,x)/x+m*m*f),0)
for u in (a,b*x):
    eq(s.diff(u/x,x,2)+2*s.diff(u/x,x)/x)
# Matrix variation and adjoint reduction.
B=s.Matrix([[1,1],[0,1]])
I=s.eye(2); N=B-I; Z=s.zeros(2)
eq(N**2,Z)
Phi=s.exp(x)*(I+x*N)
eq(Phi.diff(x),B*Phi)
eq(Phi.det(),s.exp(2*x))
eq(Phi.subs(x,0),I)
v=s.Matrix([a,b]); eq(Phi*v,s.Matrix([s.exp(x)*(a+b*x),b*s.exp(x)]))
V=s.Matrix([x,x**2])
W=s.exp(-x)*(I-x*N)
eq(W*Phi,I);eq(W.diff(x),-W*B)
g=W*V; C=g.applyfunc(lambda t:s.integrate(t,x)); Y=Phi*C
eq(Y.diff(x)-B*Y,V)
# Two-dimensional scalar reduction: signs of the Riccati and linear equations.
P0,P1,Q0,Q1,theta,T0,T1,Z0=s.symbols('P0 P1 Q0 Q1 theta T0 T1 Z0')
At=P0+theta*P1; Bt=Q0+theta*Q1
dotTheta=Bt-At*theta
eq((T0-At*(a-theta*Z0)-Bt*Z0)+theta*T1+dotTheta*Z0,T0+theta*T1-At*a)
for m0 in (-2,0,3):
    t=s.exp(m0*x)*(a+s.integrate(s.exp(-m0*x)*x,x))
    eq(s.diff(t,x)-m0*t,x)
# Riccati correction p256: direct substitution with a constant particular solution.
# y'+y=2y²-1 has X=1; the reduced linear equation is v'+3v=-2.
v=c*s.exp(-3*x)-s.Rational(2,3)
Y=1+1/v
eq(s.diff(v,x)+3*v,-2)
eq(s.diff(Y,x)+Y,2*Y**2-1)
# Resonance correction p319 and degenerate Taylor coefficients p331.
Z=-s.exp(x)/3+x*s.exp(2*x+1)/4
eq(s.diff(Z,x,2)-4*Z,s.exp(x)+s.exp(2*x+1))
eq(s.diff(s.cos(m*x),x,2)-m*m*s.cos(m*x),-2*m*m*s.cos(m*x))
eq(s.diff(x*s.sin(m*x),x,2)+m*m*x*s.sin(m*x),2*m*s.cos(m*x))
for n in (0,1,3,4):
    Y=-b*x*x/(2-n)+c*x**n
    eq(x*s.diff(Y,x)-n*Y+b*x*x)
xx=s.symbols('xx',positive=True)
Y=xx*xx*(c-b*s.log(xx))
eq(xx*s.diff(Y,xx)-2*Y+b*xx**2)
print(f'{count} selected exact checks passed.')
