"""Independent exact identities for selected editorial notes (Python 3, SymPy)."""
import sympy as s

checks = []
def exact(name, actual, expected=0):
    assert s.simplify(actual - expected) == 0, (name, actual, expected)
    checks.append(name)

x, t, c, u, v = s.symbols("x t c u v", real=True)
F, G = s.Function("F"), s.Function("G")
wave = F(x+c*t)+G(x-c*t)
exact("characteristic wave", s.diff(wave,t,2), c*c*s.diff(wave,x,2))
for m in range(1,7):
    p, g = x**(m+1), x**m
    w = (p.subs(x,x+c*t)+p.subs(x,x-c*t))/2+s.integrate(g.subs(x,u),(u,x-c*t,x+c*t))/(2*c)
    exact(f"wave PDE polynomial {m}", s.diff(w,t,2), c*c*s.diff(w,x,2))
    exact(f"wave displacement {m}", w.subs(t,0), p)
    exact(f"wave velocity {m}", s.diff(w,t).subs(t,0), g)
for m in range(1,6):
    f = s.sin(m*x)
    exact(f"stationary saddle direction {m}", s.integrate(s.diff(f,x)**2-2*f**2,(x,0,s.pi)), s.pi*(m*m-2)/2)

r = s.Function("r")(t)
X, Y = r*s.cos(t), r*s.sin(t)
N = r*r+2*s.diff(r,t)**2-r*s.diff(r,t,2)
exact("polar velocity norm", s.diff(X,t)**2+s.diff(Y,t)**2,r*r+s.diff(r,t)**2)
exact("polar determinant",s.diff(X,t)*s.diff(Y,t,2)-s.diff(Y,t)*s.diff(X,t,2),N)
a = s.symbols("a",positive=True)
exact("constant radius",N.subs(r,a).doit(),a*a)
exact("vertical line",N.subs(r,a/s.cos(t)).doit(),0)
for b in [-3,-1,0,1,3]:
    exact(f"logarithmic spiral {b}",N.subs(r,a*s.exp(b*t)).doit(),a*a*(1+b*b)*s.exp(2*b*t))
X,Y = s.sin(t),s.cos(t)
chart_formula=(s.diff(X,t)*s.diff(Y,t,2)-s.diff(Y,t)*s.diff(X,t,2))/s.diff(X,t)**3
exact("unit speed chart sign +",chart_formula,s.diff(Y,t,2)/(1-s.diff(Y,t)**2)**2)
X=-X
chart_formula=(s.diff(X,t)*s.diff(Y,t,2)-s.diff(Y,t)*s.diff(X,t,2))/s.diff(X,t)**3
exact("unit speed chart sign -",chart_formula,s.diff(Y,t,2)/(1-s.diff(Y,t)**2)**2)
P=1+s.log(1+x).series(x,0,6).removeO()
for j in range(6):
    exact(f"Taylor jet {j}",s.diff(P,x,j).subs(x,0),s.diff(1+s.log(1+x),x,j).subs(x,0))
q=s.Rational(2)
p=s.log(x).series(x,q,4).removeO()
M=p-p.subs(x,0)*((x-q)/(-q))**4
exact("zero constant forced",M.subs(x,0))
for j in range(4):
    exact(f"no constant, contact order {j}",s.diff(M-p,x,j).subs(x,q))

y=s.Function("y")(x)
L=s.sqrt(1+s.diff(y,x)**2)
mom=s.diff(L,s.diff(y,x))
exact("length Euler derivative",s.diff(mom,x),s.diff(y,x,2)/(1+s.diff(y,x)**2)**s.Rational(3,2))
energy=L-s.diff(y,x)*mom
exact("Beltrami identity",s.diff(energy,x),-s.diff(y,x)*s.diff(mom,x))
z=s.symbols("z",positive=True)
exact("spherical metric meridian",s.cos(z)**2+s.sin(z)**2,1)
for k in range(5):
    assert s.limit(z**k*s.exp(-z),z,s.oo)==0
    checks.append(f"flat extension exponential beats power {k}")
print(f"{len(checks)} exact checks passed")
