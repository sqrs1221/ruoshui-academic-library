"""Exact checks for selected independent derivations in Monge R94."""
from itertools import product
import sympy as s

checks = 0
def eq(a, b=0):
    global checks
    assert s.simplify(a-b) == 0, (a,b)
    checks += 1

x, y, z, u, v, t = s.symbols("x y z u v t", real=True)
a, b, c = s.symbols("a b c", positive=True)
solution = s.Matrix([(b*b+c*c-a*a)/2, (c*c+a*a-b*b)/2, (a*a+b*b-c*c)/2])
for lhs, rhs in zip(s.Matrix([[0,1,1],[1,0,1],[1,1,0]])*solution,[a*a,b*b,c*c]):
    eq(lhs,rhs)
for radii, count in [((1,1,1),8),((s.sqrt(2),1,1),4),((2,1,1),0)]:
    v2=list(solution.subs(dict(zip((a,b,c),radii))))
    axes=[[] if q<0 else [s.Integer(0)] if q==0 else [-s.sqrt(q),s.sqrt(q)] for q in v2]
    ps=list(product(*axes))
    eq(len(ps), count)
    for xp,yp,zp in ps:
        for lhs,rhs in zip((yp**2+zp**2,zp**2+xp**2,xp**2+yp**2),radii):
            eq(lhs,rhs**2)
r=s.Matrix([u,v,u*v])
n=r.diff(u).cross(r.diff(v))
eq(n.dot(r.diff(u)))
eq(n.dot(r.diff(v)))
eq(n[2],1)
eq((z-v*x-u*(y-v)).subs(z,x*y),(x-u)*(y-v))
p=s.Matrix([s.cos(t),s.sin(t)])
I=p+(c-t)*p.diff(t)
eq(I.diff(t).dot(p.diff(t)))
eq(I.diff(t).subs(t,c).norm())
eq(s.expand((I.subs(t,t+2*s.pi)-I).dot(p.diff(t))),-2*s.pi)
# Fourth lecture: equidistance to 4 distinct noncoplanar points.
P=[s.Matrix(w) for w in ((0,0,0),(2,0,0),(0,4,0),(0,0,6))]
Q=s.Matrix([1,2,3])
for q in P:
    eq((q-Q).dot(q-Q),14)
eq(s.Matrix.hstack(*P[1:]).det(),48)
# Incenter of coordinate tetrahedron with slanted face x+y+z=1.
R=1/(3+s.sqrt(3))
eq((1-3*R)/s.sqrt(3),R)
# Orthogonal normals to z=xy meet on focal loci on its principal section.
H=s.hessian(x*y,(x,y))
for vec,k in [(s.Matrix([1,1]),1),(s.Matrix([1,-1]),-1)]:
    for a0 in H*vec-k*vec:
        eq(a0)
# Degree test in the shared-ruling proof.
A,B,C,D,E,F=s.symbols("A B C D E F")
h=A+B*v+C*v**2
constraints=s.solve([h.subs(v,n0) for n0 in (0,1,-1)],(A,B,C))
eq(h.subs(constraints))
print(f"PASS: {checks} exact assertions")
