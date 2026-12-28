"""Independent exact checks for selected formulas and calculations in R95."""
from fractions import Fraction as Q
import sympy as s

n = 0
def eq(a, b=0):
    global n
    assert s.simplify(a-b) == 0, (a,b)
    n += 1

def cont(a):
    p0,p1,q0,q1=0,1,1,0
    out=[]
    for c in a:
        p0,p1,q0,q1=p1,c*p1+p0,q1,c*q1+q0
        out.append(Q(p1,q1))
    return out

cf=cont([3,2,3,5,7,3])
assert cf==[Q(3),Q(7,2),Q(24,7),Q(127,37),Q(913,266),Q(2866,835)]
for a,b in zip(cf,cf[1:]):
    eq(abs(b-a),Q(1,a.denominator*b.denominator))
eq(cf[-1]-cf[2],Q(22,5845))
eq(cf[3]-cf[-1],Q(3,30895))
assert 127*7-24*37==1 and abs(cf[3]-cf[-1])<abs(cf[2]-cf[-1])
eq(Q(8,9)-Q(15,16)**2,Q(23,2304))
assert Q(21,20)**47 < 10 <= Q(21,20)**48
eq(Q(43725,100)*Q(2734,100),Q(11954415,1000))
for offset in range(6):
    eq(pow(10,offset,7),[1,3,2,6,4,5][offset])
for p,q in [(637,157),(267,91),(266,7)]:
    a,b=s.gcdex(p,q)[:2]
    eq(p*a+q*b,s.gcd(p,q))

x,f,g,p,q,r,u,v,w,h,k,t,a,b,c=s.symbols('x f g p q r u v w h k t a b c')
m=(-1+s.I*s.sqrt(3))/2
nroot=s.conjugate(m)
eq(m**2,nroot);eq(m*nroot,1)
eq((2+s.I)**3,2+11*s.I)
eq((2-s.I)**3,2-11*s.I)
eq((x-4)*(x*x+4*x+1),x**3-15*x-4)
eq((x+2)*(x-1)**2,x**3-3*x+2)
for root in (4,-2+s.sqrt(3),-2-s.sqrt(3)):
    eq(root**3-15*root-4)
eq(m*(h+s.I*k)/2+nroot*(h-s.I*k)/2,(-h-s.sqrt(3)*k)/2)
eq(nroot*(h+s.I*k)/2+m*(h-s.I*k)/2,(-h+s.sqrt(3)*k)/2)
eq((x**3-8*f)*(x**3+f)**2,x**9-6*x**6*f-15*x**3*f**2-8*f**3)
eq((x**3-2*f)**3-27*x**3*f**2,(x**3-8*f)*(x**3+f)**2)
eq(-4*p**3-27*q**2,-108*(q**2/4+p**3/27))
eq((a-b)**2*(a-c)**2*(b-c)**2,s.discriminant((x-a)*(x-b)*(x-c),x))
# Quartic factored into two monic quadratics with opposite linear coefficients.
quartic=(x*x+u*x+v)*(x*x-u*x+w)
eq(quartic,x**4+(v+w-u**2)*x**2+u*(w-v)*x+v*w)
eq((x**4-6*x**2+8*x-3),(x+3)*(x-1)**3)
P=x**4-6*x**2+8*x-3
eq(s.diff(P,x),4*(x+2)*(x-1)**2)
for j in range(3):eq(s.diff(P,x,j).subs(x,1))
eq(s.diff(P,x,3).subs(x,1),24)
# Three-fold angle identity in polynomial form.
eq((2*r*t)**3-3*r*r*(2*r*t)+r*r*(2*r*(3*t-4*t**3)))
# Check Newton divided differences against the independent Lagrange basis.
nodes=[-2,0,1,5]
values=[4,7,-1,2]
lag=sum(y*s.prod((x-z)/(w-z) for z in nodes if w!=z) for w,y in zip(nodes,values))
df=list(map(s.Rational,values)); coeffs=[df[0]]
for level in range(1,len(nodes)):
    df=[(df[j+1]-df[j])/(nodes[j+level]-nodes[j]) for j in range(len(df)-1)]
    coeffs.append(df[0])
new=sum(co*s.prod(x-z for z in nodes[:j]) for j,co in enumerate(coeffs))
eq(lag,new)
for v0,w0 in zip(nodes,values):eq(new.subs(x,v0),w0)
# First divided differences of a generic cubic.
T=lambda z: a+b*z+c*z*z+d*z**3
d=s.symbols('d')
diff=lambda u,v:s.cancel((T(v)-T(u))/(v-u))
eq((diff(q,r)-diff(p,q))/(r-p),c+d*(p+q+r))
eq((diff(r,t)-diff(q,r))/(t-q),c+d*(q+r+t))
eq((((diff(r,t)-diff(q,r))/(t-q))-((diff(q,r)-diff(p,q))/(r-p)))/(t-p),d)

# Check the trimmed fixed-divisor expansion on p. 189.
rem=2866%835; quotients=[]
while rem:
    q1,rem=divmod(835,rem)
    quotients.append(q1)
assert quotients==[2,7,18,19,46,119,417,835]
value=Q(3)
prod=1
for i,q1 in enumerate(quotients):
    prod*=q1; value+=Q((-1)**i,prod)
eq(value,Q(2866,835))
# Fourth lecture: derivative-value resultant for a monic cubic.
Y=s.symbols('Y')
F=x**3+q*x+r
eq(s.resultant(F,Y-s.diff(F,x),x),Y**3+3*q*Y**2-4*q**3-27*r**2)
# Fifth lecture: coefficient matching in the three-square quartic.
a0,b0,c0=s.symbols('a0 b0 c0')
expr=(x*x-a0*a0)**2+b0*(x+a0)**2+c0*(x-a0)**2
eq(expr,x**4+(b0+c0-2*a0*a0)*x*x+2*a0*(b0-c0)*x+a0**4+a0*a0*(b0+c0))
eq(expr,(x+a0)**2*((x-a0)**2+b0+c0)-4*a0*c0*x)
eq(Q(4,3)**2-2,Q(-2,9))

print(f"PASS: {n} exact equalities and 4 independent structural/inequality checks")
