"""Targeted exact checks for Ms 208, pp. 1–67. Requires SymPy."""
from fractions import Fraction as Q
from math import factorial
import sympy as s

checks = 0
def eq(lhs, rhs):
    global checks
    assert s.simplify(s.sympify(lhs)-s.sympify(rhs)) == 0, (lhs, rhs)
    checks += 1

# Pp. 5–8: versine from projection on the diameter; signs and uniform error.
c, R = s.symbols('c R', real=True, positive=True)
eq((c**2/(2*R))/c, c/(2*R))
eq(s.limit(s.Symbol('h')**2/s.Symbol('h'),s.Symbol('h'),0),0)
for m in (2,3,5,101,102):
    k = m//2
    eq(Q(k,m)+Q(2*(m-k),m), Q(2)-Q(k,m))
    assert Q(1,2) <= Q(m-k,m) <= Q(1,2)+Q(1,2*m)

# Pp. 25–28: normal line and differential identities.
x, y, p, k = s.symbols('x y p k', real=True)
eq((x+p*(-y))-x,-p*y)
eq(s.diff(x**2,x)*k, 2*x*k)
eq(s.diff(2*s.log(x),x),2/x)
assert s.limit(s.sqrt(x**2)/x,x,0,dir='+') == 1
assert s.limit(s.sqrt(x**2)/x,x,0,dir='-') == -1

# Pp. 29–31: toward the required uniform tail, and the actual e partial sum.
for n in (1,2,4,16,32):
    # A moving tail of length n of the harmonic series does not tend to 0.
    assert sum(Q(1,j) for j in range(n+1,2*n+1)) >= Q(1,2)
    checks += 1
S10=sum(Q(1,factorial(j)) for j in range(11))
eq(S10,Q(9864101,3628800))
assert Q(1,factorial(11))*Q(12,11)<Q(1,10**7)
checks += 1

# Pp. 46–49: binomial recurrence and a series/derivative boundary test.
m=s.symbols('m')
for n in range(8):
    term=lambda j: s.prod(m-i for i in range(j))/factorial(j)
    eq(term(n+1),term(n)*(m-n)/(n+1))
for n in (2,4,8):
    eq(sum((-1)**j for j in range(n)),0)
    eq(sum((-1)**j for j in range(n+1)),1)

# Pp. 60–67: exponential ODE, multiplicity and inverse principal branches.
C=s.symbols('C',real=True)
eq(s.diff(s.exp(-x)*C*s.exp(x),x),0)
eq(s.diff(C*s.exp(x),x),C*s.exp(x))
xp=s.symbols('xp',positive=True)
eq(s.diff(xp**xp,xp),xp**xp*(1+s.log(xp)))
P=(x-2)**4*(x+1)**3
eq(s.diff(P,x),(x-2)**3*(x+1)**2*(7*x-2))
for point,order in ((2,3),(-1,2)):
    for j in range(order):
        eq(s.diff(P,x,j+1).subs(x,point),0)
    assert s.diff(P,x,order+1).subs(x,point)!=0
    checks += 1
eq(s.diff(s.cos(x),x),-s.sin(x))
eq(s.sqrt(1-s.sin(s.pi)**2),1)
eq(s.cos(s.pi),-1)
neg=s.symbols('u',positive=True)
for q in (-5,-2,2,5):
    eq(s.diff(s.acos(1/x),x).subs(x,q),1/(abs(q)*s.sqrt(q*q-1)))
    eq(s.diff(s.asin(1/x),x).subs(x,q),-1/(abs(q)*s.sqrt(q*q-1)))
eq(s.diff(s.acos(1/x),x).subs(x,-2),1/(2*s.sqrt(3)))
print(f'{checks} exact arithmetic or symbolic checks passed; selected checks only.')
