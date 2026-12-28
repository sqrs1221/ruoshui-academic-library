"""Independent exact checks of selected R90 editorial derivations."""
from sympy import Matrix, Rational, cos, sin, symbols, factor, expand, simplify, pi, sqrt
x,y,z,r,u,v,t=symbols("x y z r u v t", real=True)
checks={}
def check(name, expr):
    assert simplify(expr) == 0, (name, expr)
    checks[name] = "PASS"
c1=y*y+z*z-r*r; c2=x*x+z*z-r*r
check("equal-cylinder elimination",c2-c1-(x-y)*(x+y))
for s in (-1,1):
    check(f"reverse inclusion {s}",(c2-c1).subs(x,s*y))
    e=Matrix([s/sqrt(2),1/sqrt(2),0])
    check(f"in-plane unit coordinate {s}",e.dot(e)-1)
    k=Matrix([0,0,1])
    p=sqrt(2)*r*cos(t)*e+r*sin(t)*k
    for j,f in enumerate((c1,c2),1):
        check(f"ellipse parameter {s}, cylinder {j}",f.subs(dict(zip((x,y,z),p))))
    check(f"north pole {s}",sum((p.subs(t,pi/2)-r*k).applyfunc(lambda q:q*q)))
    check(f"south pole {s}",sum((p.subs(t,3*pi/2)+r*k).applyfunc(lambda q:q*q)))
e1=Matrix([1,1,0]); e2=Matrix([-1,1,0])
check("branch tangents orthogonal at poles", e1.dot(e2))
r1,r2=symbols("r1 r2",positive=True)
check("unequal radii elimination",(x*x+z*z-r2*r2)-(y*y+z*z-r1*r1)-(x*x-y*y+r1*r1-r2*r2))
c,s,k,R=symbols("c s k R",real=True,nonzero=True)
xx=R*c-k*z*s; yy=R*s+k*z*c
check("hyperboloid ruling identity",xx**2+yy**2-(R**2+k*k*z*z)*(c*c+s*s))
z0=-R*s/(k*c); x0=R/c
check("finite tangent",x0*xx-k*k*z0*z-R**2)
check("asymptotic projection plus",xx.subs({c:0,s:1})+k*z)
check("asymptotic projection minus",xx.subs({c:0,s:-1})-k*z)
check("equal-altitude ellipse factorization",(2*u-u*u)-(2*v-v*v)-(u-v)*(2-u-v))
check("both algebraic branches",((2*u-u*u)-(2*v-v*v)).subs(v,2-u))
check("shifted cones give bounded section",z*z-(z-1)**2-(2*z-1))
print(f"{len(checks)} exact symbolic checks passed")
