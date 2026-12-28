"""Selected exact cross-checks of Laplace R96 emendations and added examples."""
from fractions import Fraction as F
from itertools import product
import sympy as s

checks = 0
def ok(x):
    global checks
    assert x
    checks += 1
def eq(a,b=0):
    ok(s.simplify(a-b)==0)

def finite(q,b):
    while (d:=s.gcd(q,b))>1:
        q//=d
    return q==1

ok(finite(40,10));ok(not finite(40,2))
eq(F(3,40),F(75,1000))
for b in range(2,13):
    for n in (293,568,1002):
        digits=[];v=n
        while v:
            v,d=divmod(v,b);digits.append(d)
        eq(sum(d*b**j for j,d in enumerate(digits)),n)
for A,B in [(1,2),(2,1),(-1,-2),(-2,-1)]:
    eq(A*A+B*B,5);eq((A+B)**2,9)
x,y,z,a,b,c,p,q,r,Q,R,S=s.symbols('x y z a b c p q r Q R S')
eq((x+y)**3+p*(x+y)+q,x**3+y**3+(3*x*y+p)*(x+y)+q)
eq(s.discriminant(x**3+p*x+q,x),-108*(q*q/4+p**3/27))
eq((x-a)*(x-b)*(x-c),x**3-(a+b+c)*x*x+(a*b+a*c+b*c)*x-a*b*c)
pol=x*(x-1)**2
eq(s.gcd(pol,s.diff(pol,x)),x-1)
eq(s.gcd(pol,x*s.diff(pol,x)),x*(x-1))
eq(s.resultant(x*x+y-5,x+y-3,x),y*y-5*y+4)
eq((x+2/x)/2-a-((x-a)**2/(2*x)),(2-a*a)/(2*x))
eq((F(3,2)+2/F(3,2))/2,F(17,12))
# Sphere, with x face-sides, y vertex-valence, Euler's characteristic 2.
sol=[]
for x0,y0 in product(range(3,7),repeat=2):
    d=F(1)-F(x0,2)+F(x0,y0)
    if d>0:
        n=2/d
        if n.denominator==1:sol.append((x0,y0,int(n)))
ok(sol==[(3,3,4),(3,4,8),(3,5,20),(4,3,6),(5,3,12)])
eq(s.chebyshevt(2,x)-a,2*x*x-1-a)
eq(s.chebyshevt(2,s.sqrt(2)),3)
eq(s.chebyshevt(2,-s.sqrt(2)),3)
eq(s.prod(x-v for v in (1,-1,s.I,-s.I)),x**4-1)
eq(abs(2-1)*abs(2+1)*abs(2-s.I)*abs(2+s.I),15)
# Complex cubic branches checked after choosing their product.
om=(-1+s.sqrt(3)*s.I)/2
for j in range(3):
    t=(2+s.I)*om**j; u=(2-s.I)*s.conjugate(om)**j
    eq(t*u,5);eq((t+u)**3-15*(t+u)-4)
# Generic quartic from the three square-root parameters.
r1=a+b+c;r2=a-b-c;r3=-a+b-c;r4=-a-b+c
Q4=s.Poly(s.prod(x-v for v in (r1,r2,r3,r4)),x)
eq(Q4.nth(3),0)
eq(Q4.nth(2),-2*(a*a+b*b+c*c))
eq(Q4.nth(1),-8*a*b*c)
eq(Q4.nth(0),(a*a-b*b-c*c)**2-4*b*b*c*c)
# Cusp exponent +5/2: reflected half-plane has finite common endpoint.
T=s.symbols('T', positive=True);X=-T*T;Y=a*X*X+b*T**5
eq((Y-a*X*X)**2,b*b*(-X)**5)
eq(s.limit(Y,T,0,dir='+'),0)
# First 20 trial transmissions: parity recursion checked against a binomial sum.
p=F(1,10); g=F(1)
for j in range(1,21):
    g=(1-p)*g+p*(1-g)
    eq(g,(1+(1-2*p)**j)/2)
eq(g,sum(s.binomial(20,j)*(F(1,10)**j)*(F(9,10)**(20-j)) for j in range(0,21,2)))
ok(F(9,10)**20<F(1,8)<g)
eq(F(2,6),F(1,3));eq(F(1,6)**2,F(1,36))
print(f"PASS: {checks} exact assertions")
