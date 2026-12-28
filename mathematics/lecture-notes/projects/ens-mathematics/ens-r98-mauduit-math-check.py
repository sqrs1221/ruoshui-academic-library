"""Selected exact checks of Ms 208 continuation, not automated full-text proof."""
import sympy as s
x,t,h,z=s.symbols('x t h z',real=True)
a=s.symbols('a',positive=True)
b=s.symbols('b',real=True)
count=0
def eq(lhs,rhs):
    global count
    if isinstance(lhs,s.MatrixBase):
        for i,j in zip(lhs,rhs): eq(i,j)
        return
    assert s.simplify(s.trigsimp(lhs-rhs))==0,(lhs,rhs)
    count+=1
# Higher differential and implicit-curve elimination.
eq(s.diff(t**6,t,2).subs(t,1),30)
eq((6*t**2*(2*t)**2+3*t**4*2).subs(t,1),30)
for n in range(1,8):
    eq(s.diff(s.log(x),x,n),(-1)**(n-1)*s.factorial(n-1)/x**n)
m,n=s.symbols('m n')
w=2*m*x+n*x*x
eq(w-x*s.diff(w,x)+x*x*s.diff(w,x,2)/2,0)
v=s.Function('v')(x)
eq(x*v-x*s.diff(x*v,x)+x*x*s.diff(x*v,x,2)/2,x**3*s.diff(v,x,2)/2)
# Taylor polynomials: precisely the first omitted term for degree k+1.
for k in range(1,8):
    f=x**(k+1)
    P=sum(s.diff(f,x,j).subs(x,z)*h**j/s.factorial(j) for j in range(k+1))
    eq(f.subs(x,z+h)-P,h**(k+1))
for k in (1,3,5,7,9):
    eq(s.diff(s.atan(x),x,k).subs(x,0)/s.factorial(k),s.Rational((-1)**((k-1)//2),k))
eq(s.limit((x-s.sin(x))/x**3,x,0),s.Rational(1,6))
eq(s.limit(s.sin(x)**3/(x-s.Rational(3,2)*s.sin(2*x)),x,0),0)
eq(s.limit(s.sin(x)**3/(x-s.sin(2*x)/2),x,0),s.Rational(3,2))
eq(s.limit((x**x-x)/(x-1)**2,x,1),1)
eq(s.limit((x**x-x)/(1-x+s.log(x)),x,1),-2)
eq(s.limit((1-x)*s.tan(s.pi*x/2),x,1),2/s.pi)
eq(s.limit((s.sqrt(1-x*x)-(1-x*x/2))/x**4,x,0),-s.Rational(1,8))
# Helix, orthogonal projections, and the two-point angle calculation.
r=s.Matrix([a*s.cos(t),a*s.sin(t),b*t])
u=r.diff(t); v=u.diff(t); w=v.diff(t)
cross=u.cross(v)
eq(cross,s.Matrix([a*b*s.sin(t),-a*b*s.cos(t),a*a]))
eq(u.dot(u),a*a+b*b)
eq(cross.dot(cross),a*a*(a*a+b*b))
eq(cross.dot(w),a*a*b)
eq(cross.dot(w)/cross.dot(cross),b/(a*a+b*b))
eq(s.sqrt(cross.dot(cross))/u.dot(u)**s.Rational(3,2),a/(a*a+b*b))
eq(u.dot(cross),0); eq(v.dot(cross),0)
T=s.Matrix([1,0,0]); K=s.Matrix([0,a,0])
U=h*T+h*h*K/2; V=h*T+3*h*h*K/2
eq(U.cross(V),h**3*T.cross(K))
# Surface normal and real feasibility of the translated-cylinder strip.
p,q,X,Y,B=s.symbols('p q X Y B',real=True)
normal=s.Matrix([-p,-q,1])
eq(normal.dot(s.Matrix([1,0,p])),0)
eq(normal.dot(s.Matrix([0,1,q])),0)
eq((X**2+(Y-B)**2-a*a).subs(B,Y+s.sqrt(a*a-X*X)),0)
eq((X**2+(Y-B)**2-a*a).subs({X:a,B:Y}),0)
assert s.solve((X**2+(Y-B)**2-a*a).subs({X:2,Y:0,a:1}),B)==[]
count+=1
print(f'{count} selected exact checks passed.')
