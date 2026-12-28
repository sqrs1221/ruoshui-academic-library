"""Exact targeted checks for the third Ms 208 fascicle (SymPy)."""
import sympy as s
x,y,z,t,h=s.symbols("x y z t h",real=True)
R=s.symbols("R",positive=True)
Q=s.Rational
checks=0
def eq(a,b=0):
    global checks
    assert s.simplify(s.trigsimp(a-b))==0,(a,b)
    checks+=1
# Shape data: graph at the origin, signed Euler interpolation, zero directions.
f=(x*x-2*y*y)/2
Hu=s.hessian(f,(x,y))
for u,v,ans in [(1,0,1),(0,1,-2),(s.sqrt(6)/3,s.sqrt(3)/3,0)]:
    V=s.Matrix([u,v])
    eq(V.dot(V),1)
    eq((V.T*Hu*V)[0],ans)
# Partial fraction coefficients, including a second-order pole.
pair=(1/x-1/(x-1)+1/(x-1)**2)
eq(pair,1/(x*(x-1)**2))
eq(s.diff(s.log(x)-s.log(x-1)-1/(x-1),x),pair)
for m in range(2,9):
    eq(s.diff((x-1)**(1-m)/(1-m),x),1/(x-1)**m)
# Quadratic radical and trigonometric substitution.
a=s.symbols('a',positive=True)
eq(s.diff(s.asin(x/a),x),1/s.sqrt(a*a-x*x))
eq(s.diff(s.log(x+s.sqrt(x*x+a*a)),x),1/s.sqrt(x*x+a*a))
for n in range(2,8):
    F=-s.cos(x)*s.sin(x)**(n-1)/n
    eq(s.diff(F,x)+Q(n-1,n)*s.sin(x)**(n-2),s.sin(x)**n)
eq(s.diff(2*s.atan(t),t),2/(1+t*t))
eq((2/(1+t*t))/(2+(1-t*t)/(1+t*t)),2/(3+t*t))
eq(s.diff(2*s.atan(t/s.sqrt(3))/s.sqrt(3),t),2/(3+t*t))
# Euler integrals and normalization.
for n in range(1,7):
    eq(s.integrate(s.exp(-x)*x**(n-1),(x,0,s.oo)),s.factorial(n-1))
for p,q in [(1,1),(2,2),(2,3),(4,2),(5,3)]:
    eq(s.integrate(x**(p-1)*(1-x)**(q-1),(x,0,1)),s.factorial(p-1)*s.factorial(q-1)/s.factorial(p+q-1))
eq(2*s.integrate(1,(t,0,s.pi/2)),s.pi)
# Exact forms, punctured-plane period and exceptional solution.
U=s.log(y-x)-y/(y-x); wrong=s.log(y-x)+y/(y-x)
M=(x-2*y)/(y-x)**2; N=y/(y-x)**2
eq(s.diff(U,x),M); eq(s.diff(U,y),N)
eq(s.diff(M,y),s.diff(N,x)); eq(s.diff(M,y),2*y/(y-x)**3)
assert s.simplify(s.diff(wrong,x)-M)!=0
checks+=1
eq((x-2*y+y).subs(y,x))
eq(s.diff(s.log(x/y)+x*y/(x-y),x),1/x-y*y/(x-y)**2)
eq(s.diff(s.log(x/y)+x*y/(x-y),y),x*x/(x-y)**2-1/y)
eq(s.diff(x*y*z,x,y),s.diff(x*y*z,y,x))
period=s.simplify((-y*s.diff(s.cos(t),t)+x*s.diff(s.sin(t),t)).subs({x:s.cos(t),y:s.sin(t)}))
eq(s.integrate(period,(t,0,2*s.pi)),2*s.pi)
# One-step Euler local error for y'=y with y(0)=1.
eq(s.limit((s.exp(h)-1-h)/h**2,h,0),Q(1,2))
print(f"{checks} selected exact checks passed.")
