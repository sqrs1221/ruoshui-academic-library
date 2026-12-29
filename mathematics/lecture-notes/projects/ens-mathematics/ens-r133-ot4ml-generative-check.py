"""Reproducible exact spot-checks of the added derivations (Python / SymPy)."""
import sympy as s
n = 0
def eq(lhs, rhs):
    global n
    delta = lhs - rhs
    if isinstance(delta, s.MatrixBase):
        assert all(s.simplify(x) == 0 for x in delta), delta
    else:
        assert s.simplify(delta) == 0, delta
    n += 1

t, x, th, a, z = s.symbols('t x th a z', real=True)
A, B = s.diag(4, 1), s.Matrix([[20, 8], [8, 5]])
D, U = s.diag(2, 1), s.Matrix([[2, 1], [1, 2]])
T = D*U*D.inv()
eq(U**2, D.inv()*B*D.inv())
eq(T*A*T.T, B)
eq(s.trace((s.eye(2)-T)*A*(s.eye(2)-T).T), 10)
eq(s.trace(D*B*D), 85)
eq((D*B*D).det(), 144)
eq(s.trace(A+B) - 2*s.sqrt(s.trace(D*B*D) + 2*s.sqrt((D*B*D).det())), 30-2*s.sqrt(109))
assert T != T.T and (A*B-B*A) != s.zeros(2)
n += 1
r, sigma = s.symbols('r sigma', positive=True)
u, v = s.exp(-r), s.sqrt(1-s.exp(-2*r))
eq(s.diff(u, r)/u, -1)
eq(s.diff(u,r)*v**2/u-s.diff(v,r)*v, -1)
eq(s.integrate(2*sigma**2*s.exp(-2*(r-t)), (t,0,r)), sigma**2*(1-s.exp(-2*r)))
eq(s.integrate(1, (t,0,1)),1)
eq(s.diff(((th-1)**4+(th+1)**4)/2-(th**2+1)**2, th), 8*th)
eps = s.symbols('epsilon', positive=True)
k = s.exp(-(x-z)**2/(2*eps))
eq(eps*s.diff(k,x), (z-x)*k)
eq(s.integrate(s.exp(-x),(x,0,s.oo)),1)
eq(-s.integrate(s.diff(s.exp(-x),x),(x,0,s.oo)), 1)
eq(2*s.integrate(s.exp(-x),(x,0,s.oo)),2)
eq(s.diff(s.log(s.exp(x*a)).rewrite(s.log),x), a)
eq(s.diff((a+t)**2,t).subs(t,0),2*a)
eq(s.diff(s.exp(a*z-a**2),z).subs(z,a), a)
# Gaussian Fisher / KL: different normalization and sign conventions.
q, h = s.symbols('q h', positive=True)
m, b = s.symbols('m b', real=True)
u_prime = -(x-m)/q+(x-b)/h
half_var = -s.diff(u_prime,x)-u_prime**2/2+u_prime*(x-b)/h
eq(-s.diff(2*half_var,x), -2*(m-b)/h**2+2*(1/q**2-1/h**2)*(x-m))
eq(-s.diff(2*half_var,x).diff(x)*(2*q), 4*(1/q-q/h**2))
eq(2*q*(1/q-1/h), 2-2*q/h)
# Scalar Sinkhorn cross coefficient; the sign/normalization can be checked exactly.
tau = lambda r: (s.sqrt(eps**2+16*r**2)-eps)/(4*r)
eq(-4*q*(tau(q)-tau(s.sqrt(q))/s.sqrt(q)),
   4*s.sqrt(q+eps**2/16)-4*s.sqrt(q**2+eps**2/16))
eq(s.limit(tau(r),eps,0),1)
eq(s.limit(tau(r),r,0),0)
c, kappa, lam = s.symbols('c kappa lam',real=True)
phi=c+kappa*r+lam*r**2/2
eq(s.diff(phi,r)**2, kappa**2-2*lam*c+2*lam*phi)
eq((s.diff(x**3,x)**2).subs(x,0),0)
eq(((s.diff(x**3,x)**2).subs(x,-1)+(s.diff(x**3,x)**2).subs(x,1))/2,9)
S, Q = s.Matrix([[3,1],[1,2]]), s.Matrix([[2,-1],[-1,3]])
d, P = Q.inv(), S.inv()
e, y = s.Matrix([1,-2]), s.Matrix([x,z])
du = (d-P)*y+d*e
half_f = -s.trace(d-P)-du.dot(du)/2+du.dot(d*(y+e))
eq(-2*s.Matrix([half_f.diff(x),half_f.diff(z)]), -2*d**2*e+2*(P**2-d**2)*y)
L, G = s.Matrix([[1,2],[2,-1]]), s.Matrix([[-2,1],[1,4]])
eq(s.trace(G*(L*S+S*L)),2*s.trace(G*L*S))
s0 = s.symbols('s0',positive=True)
st = s0/s.sqrt(1+6*s0**2*t)
Xt = x/s.sqrt(1+2*t*x*x)
eq(st.diff(t),-3*st**3)
eq(Xt.diff(t),-Xt**3)
eq(s.diff(st**2,t).subs(t,0),-6*s0**4)
root = s.sqrt(eps**2+16*r*r)
psi = -(root-eps)/2-eps/2*s.log(2*eps/(root+eps))
eq(psi.diff(r),-2*tau(r))
print(f'{n} exact checks passed')
