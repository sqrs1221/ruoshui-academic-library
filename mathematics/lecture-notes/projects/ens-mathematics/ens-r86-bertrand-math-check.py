
"""Ms 218 本轮：可复查的独立算例和代数核查。"""
import math
import sympy as S
N=0
def eq(a,b):
 global N
 assert S.trigsimp(S.simplify(a-b))==0,(a,b)
 N+=1
def near(a,b,eps):
 global N
 assert abs(a-b)<eps,(a,b)
 N+=1
m,z=S.symbols('m z')
eq(((m+z)+(m+180-z)-180)/2,m)
phi,d,H=S.symbols('phi d H',real=True)
s=S.Matrix([S.cos(d)*S.cos(H),S.cos(d)*S.sin(H),S.sin(d)])
t=S.Matrix([S.cos(phi),0,S.sin(phi)])
eq(s.dot(t),S.sin(phi)*S.sin(d)+S.cos(phi)*S.cos(d)*S.cos(H))
eq(s.dot(t).subs(H,-H),s.dot(t))
eq(s.dot(t).subs({phi:S.pi/4,d:0,H:S.pi/4}),S.Rational(1,2))
# 两平面反射轴线夹角 w 时，两反射的复合是旋转 2w。
w=S.symbols('w',real=True)
R=S.Matrix([[S.cos(w),-S.sin(w)],[S.sin(w),S.cos(w)]])
F=S.diag(1,-1)
R2=R*R
for a,b in zip(R*F*R.T*F,R2):eq(a,b)
# 地平线：高度 100m，对应无折射俯角 1°。
near(.1*math.cos(math.radians(1))/(1-math.cos(math.radians(1))),656.477937,0.0001)
near(.1*(1/math.cos(math.radians(1))-1)**-1,656.477937,0.0001)
near(1296000/50.1,25868.263473,0.00001)
R,h,u=S.symbols('R h u',positive=True)
eq(S.diff(S.log((1+S.sin(u))/S.cos(u)),u),1/S.cos(u))
a,e,E=S.symbols('a e E',real=True)
X=a*(S.cos(E)-e); Y=a*S.sqrt(1-e**2)*S.sin(E)
rho=a*(1-e*S.cos(E))
eq(X**2+Y**2,rho**2)
eq((X*Y.diff(E)-Y*X.diff(E))/2,a*a*S.sqrt(1-e**2)*(1-e*S.cos(E))/2)
eq(S.diff(E-e*S.sin(E),E),1-e*S.cos(E))
eq((S.cos(E)-e)**2+(1-e**2)*S.sin(E)**2,(1-e*S.cos(E))**2)
eq((1+e)/(1-e),(a*(1+e))/(a*(1-e)))
for eps,mean in [(0.0168,0.45),(0.55,3.5),(0.8,-1.25),(0.95,6.1)]:
 lo,hi=mean-eps,mean+eps
 for _ in range(60):
  mid=(lo+hi)/2
  if mid-eps*math.sin(mid)<mean:lo=mid
  else:hi=mid
 E=(lo+hi)/2
 near(E-eps*math.sin(E),mean,2e-14)
 v=math.atan2(math.sqrt(1-eps*eps)*math.sin(E),math.cos(E)-eps)
 near((1-eps*math.cos(E))*(1+eps*math.cos(v)),1-eps*eps,2e-14)
print(f'{N} 项符号或数值回算通过')

