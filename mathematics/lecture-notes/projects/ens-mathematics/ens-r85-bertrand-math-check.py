
"""卷末译注的独立代回检查；运行：python ens-r85-bertrand-math-check.py（SymPy）。"""
import sympy as S
x,a,b,C,r=S.symbols('x a b C r',real=True)
n=0
def eq(lhs,rhs):
    global n
    assert S.trigsimp(S.simplify(S.expand(lhs-rhs)))==0,(lhs,rhs)
    n+=1
L=lambda y:S.diff(y,x,2)-2*S.diff(y,x)+y
for p,q in [(1,0),(x,0),(x*x/2,S.exp(x)),(1-x+x*x/2,S.exp(x))]:
    eq(L(S.exp(x)*p),q)
y=S.exp(x)*(1-x+x**2/2)
eq(y.subs(x,0),1)
eq(S.diff(y,x).subs(x,0),0)
for z in [S.Integer(1),x*x,2-3*x*x]:
    eq(x*S.diff(z,x,2)-S.diff(z,x),0)
for z in [S.cos(2*x),S.sin(2*x)]:
    eq(S.diff(z,x,2)+4*z,0)
for k in range(1,5):
    eq(S.diff(S.exp(a*x)*x**k,x)-a*S.exp(a*x)*x**k,k*S.exp(a*x)*x**(k-1))
# 达朗贝尔法：在多项式强迫下独立代回积分因子形式。
i=S.integrate(S.exp(2*x)*(x+3*x*x),(x,0,x))
v=S.exp(-2*x)*(C+i)
eq(S.diff(v,x)+2*v,x+3*x*x)
M=S.Matrix([[-3,2],[1,1]])
for sign in [-1,1]:
    lam=-1+sign*S.sqrt(6); theta=2+sign*S.sqrt(6)
    u=S.Matrix([[1,theta]])
    for m in u*M-lam*u:eq(m,0)
# 两个旋转不变量：平方径与轴向高度。
xx,yy,zz=S.symbols('X Y Z',real=True)
P=S.Matrix([xx,yy,zz]); axis=S.Matrix([a,b,1]); flow=P.cross(axis)
eq(flow.dot(P),0)
eq(flow.dot(axis),0)
eq(flow.dot(flow),axis.dot(axis)*P.dot(P)-(axis.dot(P))**2)
print(n)

