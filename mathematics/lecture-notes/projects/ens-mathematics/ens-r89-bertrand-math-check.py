"""Exact fixtures for the proof supplements in Ms 218."""
import sympy as S
count=0
def eq(a,b):
 global count
 if isinstance(a,S.MatrixBase):
  assert all(S.simplify(v)==0 for v in (a-b)),(a,b)
 else:
  assert S.simplify(a-b)==0,(a,b)
 count+=1
def ok(b):
 global count
 assert bool(b)
 count+=1

x,y,z,t,u,h=S.symbols('x y z t u h', real=True)
n=S.Matrix([0,0,1])
horizontal=S.Matrix([2,-1,0])
v=S.Matrix([1,2,3])
projection=lambda q:q-n*(q.dot(n))
eq(horizontal.dot(v),0)
eq(projection(horizontal).dot(projection(v)),0)
eq((S.Matrix([1,2,2])).dot(S.Matrix([3,0,0])),3)
eq(S.Matrix([1,2,2]).norm(),3)
ok(projection(n).is_zero_matrix)
a=S.Matrix([1,0,0]);b=S.Matrix([0,1,0]);q=S.Matrix([0,0,h])
eq((q.dot(a.cross(b)))**2/a.cross(b).dot(a.cross(b)),h*h)
r=S.Matrix([t,u,t*u])
N=r.diff(t).cross(r.diff(u))
eq(N,S.Matrix([-u,-t,1]))
eq(N.subs(u,0).dot(S.Matrix([0,1,0])),-t)
eq(S.Matrix([t,0,0])+h*N.subs(u,0),S.Matrix([t,-h*t,h]))
eq(S.Matrix([0,1,0]).cross(N.subs(u,0)),S.Matrix([1,0,0]))
eq(S.Matrix([0,1,0]).dot(N.subs(u,0))**2+1,t*t+1)
A,B,C=S.symbols('a b c',positive=True)
eq((x*x/A**2+y*y/B**2-z*z/C**2-1).subs(y,B*u/A), (x*x+u*u)/A**2-z*z/C**2-1)
edge=S.Matrix([x,y,z]);paraboloid=z-x*y
eq(paraboloid.subs({x:t,y:u,z:u*t}),0)
eq((x*x+y*y-z*z-1).subs(y,1),(x-z)*(x+z))
eq((x*x+y*y-z*z-1).subs(y,2),x*x-z*z+3)
eq((x*x+y*y-z*z-1).subs(y,0),x*x-z*z-1)
for s in (-1,1):
 norm=S.Matrix([1,s*S.sqrt(3),0])
 P=norm/2
 eq(norm.dot(S.Matrix([2,0,t]))-2,0)
 eq(P.dot(P),1)
 eq(norm.dot(P)-2,0)
 eq(S.Matrix([2,0,0]).dot(norm)/norm.norm(),1)
U,V,W=S.symbols('U V W',real=True)
eq((((U-W)/(V-W))/((U+W)/(V+W))).subs({U:1,V:-1}),((1-W)/(1+W))**2)
eq((((x-1)/(x+1))/((y-1)/(y+1))).subs({x:2,y:S.Rational(1,2)}),-1)
th,k,c,d=S.symbols('theta k c d',real=True)
R=S.symbols('R',positive=True)
cyl=S.Matrix([R*S.cos(th),R*S.sin(th),u])
eq(cyl.diff(th).dot(cyl.diff(th)),R*R)
eq(cyl.diff(th).dot(cyl.diff(u)),0)
eq(cyl.diff(u).dot(cyl.diff(u)),1)
z_cut=c+k*R*S.cos(th)+d*R*S.sin(th)
eq((z-c-k*x-d*y).subs({x:R*S.cos(th),y:R*S.sin(th),z:z_cut}),0)
curve=S.Matrix([t,t*t,t**3])
eq(curve.diff(t).subs(t,0).cross(curve.diff(t,2).subs(t,0)),S.Matrix([0,0,2]))
eq(curve[2],t**3)
eq(curve[2].diff(t,2).subs(t,0),0)
phi,eps=S.symbols('phi epsilon',real=True)
eq(S.trigsimp((1/S.cos(phi)-1/S.cos(phi+eps))*S.cos(phi)*S.cos(phi+eps)),S.cos(phi+eps)-S.cos(phi))
eq(S.expand_trig(S.cos(phi+eps/2+eps/2)-S.cos(phi+eps/2-eps/2)).trigsimp(),-2*S.sin(phi+eps/2)*S.sin(eps/2))
ok(abs(float(2*S.Rational('20.4')/(S.Rational('9.81')*S.Rational('10.2')**2))-.04)<.0001)
i,a=S.symbols('i alpha',real=True)
eq(S.trigsimp(S.sin(i+a)-S.cos(a)*S.sin(i)),S.cos(i)*S.sin(a))
print(f'{count} 项符号或数值回算通过')
