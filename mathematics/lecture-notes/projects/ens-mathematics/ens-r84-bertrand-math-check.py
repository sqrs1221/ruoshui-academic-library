
import sympy as S
x,y,z,t,A,B,R,h,a,b,u,v=S.symbols('x y z t A B R h a b u v',real=True)
n=0
def eq(x,y):
 global n
 assert S.trigsimp(S.simplify(x-y))==0,(x,y)
 n+=1
# 轴方向的轨道切线 / 消元式
a1,b1,U,V,X,Y,Z=S.symbols('a1 b1 U V X Y Z')
d=S.Matrix([a1,b1,1]); P=S.Matrix([X,Y,Z]); N=S.Matrix([-U,-V,1])
eq(N.dot(d.cross(P)),(a1+U)*(Y+Z*V)-(b1+V)*(X+Z*U))
# 以下范例直接求导或另选积分次序
eq(S.diff(x**3*S.sin(x)+3*x**2*S.cos(x)-6*x*S.sin(x)-6*S.cos(x),x),x**3*S.cos(x))
eq(S.diff(S.exp(x)*(S.sin(x)-S.cos(x))/2,x),S.exp(x)*S.sin(x))
for k in range(1,6):
 eq(S.diff(x**k/(k),x),x**(k-1))
# 289 前后的定向面积、摆线旋转体
eq(S.integrate((1-S.cos(t))**3,(t,0,2*S.pi)),5*S.pi)
eq(S.integrate(S.Rational(1,2)*x**2/(1+x),(x,0,1)),S.log(2)/2-S.Rational(1,4))
# 294：被截区域可分成四个相同象限。
# 柱面极径 R cos(phi)；径向积分的原函数在可用范围为 -(R²-r²)^(3/2)/3。
r=S.symbols('r', positive=True)
eq(S.diff(-(R**2-r**2)**S.Rational(3,2)/3,r),r*S.sqrt(R*R-r*r))
eq(4*2*R**3*S.integrate(S.sin(t)**3,(t,0,S.pi/2))/3,16*R**3/9)
# 球面面积元与角积分，取锐角主值段后比较平方并保留正号条件
eq(S.diff(-R*S.sqrt(R*R-r*r),r),R*r/S.sqrt(R*R-r*r))
eq(S.diff(-S.asin(S.sin(A)*S.cos(t)),t),S.sin(A)*S.sin(t)/S.sqrt(1-S.sin(A)**2*S.cos(t)**2))
eq(S.integrate(R*R*S.sin(t),(t,0,S.pi))*S.pi/2,S.pi*R*R)
# 实/虚部积分以及穿孔平面反例
D=x*x+y*y
phi=-x/D; psi=y/D
for F,i,expected in [(phi,x,(x*x-y*y)/D**2),(phi,y,2*x*y/D**2),(psi,x,-2*x*y/D**2),(psi,y,(x*x-y*y)/D**2)]:
 eq(S.diff(F,i),expected)
M=-y/D; NN=x/D
eq(S.diff(M,y),S.diff(NN,x))
eq(M.subs({x:S.cos(t),y:S.sin(t)})*(-S.sin(t))+NN.subs({x:S.cos(t),y:S.sin(t)})*S.cos(t),1)
V=x*y*z+x**2*y+S.exp(z)
M,N,P=[S.diff(V,w) for w in (x,y,z)]
result=S.integrate(M.subs(x,t),(t,0,x))+S.integrate(N.subs({x:0,y:t}),(t,0,y))+S.integrate(P.subs({x:0,y:0,z:t}),(t,0,z))
eq(result,V-V.subs({x:0,y:0,z:0}))
for C,i in [(M,x),(N,y),(P,z)]:eq(S.diff(result,i),C)

# 一阶线性方程、隐式斜率分支及二阶方程的第一积分
pp,C=S.symbols('pp C')
y1=S.exp(-x)*(C+S.integrate(x*S.exp(x),x))
eq(S.diff(y1,x)+y1,x)
eq((y*pp-x)*(x*pp+y),x*y*pp**2+(y*y-x*x)*pp-x*y)
y2=a*x*x+b*x
eq(x*x*S.diff(y2,x,2)/2-x*S.diff(y2,x)+y2,0)
eq(x*S.diff(y2,x)-a*x*x-y2,0)
eq(x*S.diff(y2,x)-2*y2+b*x,0)
m=S.Matrix([(x*pp-y)/x**2,(2*y-x*pp)/x])
eq(m.jacobian([y,pp]).det(),-1/x**2)
print(n)


