"""Exact scalar and symbolic checks for selected R102 editorial notes (requires SymPy)."""

def plane_curve():
    import sympy as s
    a,b,m,t,r,y,u=s.symbols("a b m t r y u", positive=True)
    def ck(expr):
        assert s.trigsimp(s.simplify(expr))==0,expr
    ck((r*r+(m*r)**2)**3-(r*s.sqrt(1+m*m))**2*(r*r+2*(m*r)**2-r*(m*m*r))**2)
    ck(m*s.exp(m*(-s.log(m)/m))-1)
    ck(b*(2*a*t+b*t*t)-(a+b*t)**2+a*a)
    ck(27*a*(-y**3/a**2)**2-8*(3*y*y/(2*a))**3)
    ck((1-u**3-(1-u)**3)**3-27*u**3*(1-u)**3)
    X=a*(t-s.sin(t));Y=a*(1-s.cos(t))
    ck(s.diff(X,t)**2+s.diff(Y,t)**2-2*a*Y)
    ck((s.diff(X,t)*s.diff(Y,t,2)-s.diff(Y,t)*s.diff(X,t,2))**2-(a*Y)**2)
    ck(8*a*Y*(a/Y**2)**2-(2*a/Y)**3)
    ck((2*a*s.cos(t/2))**2-2*a*(2*a-Y))
    ck(s.integrate(2*a*s.sin(t/2),(t,0,2*s.pi))-8*a)
    print("10/10 exact identities checked")

def extrema():
    import sympy as s
    A,B,C,D,E,F,h,k,l=s.symbols('A B C D E F h k l')
    q=A*h**2+B*k**2+C*l**2+2*(D*h*k+E*h*l+F*k*l)
    b=B-D**2/A;c=C-E**2/A;f=F-D*E/A;cc=c-f**2/b
    def zero(x): assert s.cancel(x)==0
    zero(A*(h+(D*k+E*l)/A)**2+b*(k+f*l/b)**2+cc*l**2-q)
    H=s.Matrix([[A,D,E],[D,B,F],[E,F,C]])
    zero(A*b*cc-H.det())
    m,n,p,t=s.symbols('m n p t',positive=True)
    # Hessian at constrained product optimum = f Hess(log f), x=mt, y=nt, z=pt
    M=s.Matrix([[-1/m-1/p,-1/p],[-1/p,-1/n-1/p]])*(m*n*p)
    zero(M[0,0]+n*(m+p));zero(M[1,1]+m*(n+p));zero(M[0,1]+m*n);zero(M.det()-m*n*p*(m+n+p))
    print('6 exact assertions passed')

def reductions():
    import sympy as s
    x,k,b,r,a,u,A,B=s.symbols('x k b r a u A B',positive=True)
    z=s.sqrt(1-x*x)
    p=s.symbols('p',real=True)
    X=r*s.cos(p)-u*s.sin(p); Y=r*s.sin(p)+u*s.cos(p)
    checks=[X**2+Y**2-r**2-u**2,X*s.cos(p)+Y*s.sin(p)-r,-X*s.sin(p)+Y*s.cos(p)-u]
    f=lambda p:s.cos(p)**2/A+s.sin(p)**2/B
    checks.append(f(p)+f(p+s.pi/2)-1/A-1/B)
    for m in range(2,7):
     checks.append(s.diff(-x**(m-1)*z/m,x)+s.Rational(m-1,m)*x**(m-2)/z-x**m/z)
     checks.append(s.diff(-z/((m-1)*x**(m-1)),x)+s.Rational(m-2,m-1)*x**(2-m)/z-x**(-m)/z)
     checks.append(s.diff(-a**x/((m-1)*x**(m-1)),x)+s.log(a)/(m-1)*a**x*x**(1-m)-a**x*x**(-m))
    checks.append(s.diff(s.log(x/(1+z)),x)-1/(x*z))
    for g in checks:assert s.simplify(s.trigsimp(g))==0,g
    print(len(checks))

def limits_and_integrals():
    import sympy as s
    x,e,b,a,u,t,R,m=s.symbols('x e b a u t R m', positive=True)
    p=s.symbols('p',real=True)
    checks=[]
    def ck(v):
        assert s.simplify(s.trigsimp(v))==0, v
        checks.append(v)
    ck(s.integrate((2*x+1)/x**3,(x,1,s.oo))-s.Rational(5,2))
    ck(s.integrate((1-x)**s.Rational(-1,2),(x,0,s.Rational(1,2)))-(2-s.sqrt(2)))
    ck(s.asin(s.Rational(1,2))-s.pi/6)
    ck((s.log(e)-s.log(a)+s.log(b)-s.log(e))-s.log(b/a))
    ck(s.expand_log(s.log(u*e)-s.log(a)+s.log(b)-s.log(e)-s.log(b/a)-s.log(u),force=True))
    ck(s.expand_log(s.log(e)-s.log(u*e)+s.log(u),force=True))
    ck(s.limit(s.sin(x)/x,x,0)-1)
    ck(s.integrate(x**4*s.sin(x),(x,-s.pi,s.pi)))
    ck(s.integrate(x**3*s.cos(x),(x,-s.pi,s.pi)))
    ck(s.diff(x**(1-p)/(1-p),x)-x**(-p))
    ck(s.diff((b-x)**(1-p)/(p-1),x)-(b-x)**(-p))
    for n in [2,3,4]:
        ck(s.integrate(x**(-n),(x,e,u*e))-(e**(1-n)-(u*e)**(1-n))/(n-1))
    helix=s.Matrix([R*s.cos(t),R*s.sin(t),m*R*t])
    v=helix.diff(t);acc=v.diff(t);j=acc.diff(t);w=v.cross(acc)
    ck(w.dot(j)/w.dot(w)-m/(R*(1+m*m)))
    ck(w.dot(w)/(v.dot(v))**3-1/(R*(1+m*m))**2)
    print(f"{len(checks)} exact integral, limit and helix assertions passed")
    return len(checks)

if __name__ == '__main__':
    plane_curve()
    extrema()
    reductions()
    print(f"{10+6+20+limits_and_integrals()} selected exact checks passed")
