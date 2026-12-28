"""Reproducible tests of algebra and limiting cases in the Ms 218 notes."""
import sympy as s

n = 0
def eq(a,b):
    global n
    assert s.simplify(a-b) == 0, (a,b)
    n += 1
def sign(x, positive=True):
    global n
    assert bool(x > 0 if positive else x < 0), x
    n += 1

t,m,g,r,v0=s.symbols('t m g r v_0', positive=True)
x=s.Matrix([v0*t,-g*t**2/2])
a=x.diff(t,2)
eq(a.dot(a),g*g)
eq(x.diff(t).dot(x.diff(t)),v0*v0+g*g*t*t)
eq(a.dot(s.Matrix([1,0])),0)
w=s.symbols('omega',positive=True)
c=s.Matrix([r*s.cos(w*t),r*s.sin(w*t)])
eq(c.diff(t).dot(c.diff(t)),r*r*w*w)
eq(c.diff(t,2).dot(c.diff(t,2)),r*r*w**4)
eq(c.diff(t).dot(c.diff(t,2)),0)
eq(s.diff(m*x.diff(t).dot(x.diff(t))/2,t),m*a.dot(x.diff(t)))
def areas(f,j):
    h=s.Rational(1,2*j)
    y=[f.subs(t,k*h) for k in range(2*j+1)]
    odd=y[1::2]
    near=sum(odd)
    return (h*(2*near-(odd[0]+odd[-1])/2+(y[0]+y[-1])/2),2*h*near)
for f,cv in [(t**2,1),(2-t**2,-1)]:
    for j in (1,4):
        T,M=areas(f,j)
        E=s.integrate(f,(t,0,1))
        sign(T-E,cv==1)
        sign(E-M,cv==1)
        sign(abs(T-M)/2-abs((T+M)/2-E))
r1=s.Matrix([1,0,0]); r2=s.Matrix([0,1,1]); F1=s.Matrix([2,1,0]); F2=s.Matrix([0,0,3])
eps=s.Matrix([1,-2,1]); omg=s.Matrix([1,2,-1])
eq(F1.dot(eps+omg.cross(r1))+F2.dot(eps+omg.cross(r2)), (F1+F2).dot(eps)+(r1.cross(F1)+r2.cross(F2)).dot(omg))
eq(F1.dot(omg.cross(3*F1)),0)
eq((r1.cross(F1)+r2.cross(-F1)).dot(omg),(-omg.cross(r2-r1)).dot(F1))
M1,M2,u,v=s.symbols('m_1 m_2 u v',positive=True)
vc=(M1*u+M2*v)/(M1+M2)
eq((M1*u*u+M2*v*v-(M1+M2)*vc*vc)/2, M1*M2*(u-v)**2/(2*(M1+M2)))
P,p,Q,k,c,h,T=s.symbols('P p Q k c h T',positive=True)
a=g*p*c*c/(Q*k*k+(2*P+p)*c*c)
J=Q*k*k+2*P*c*c
pback=2*h*J/(c*c*(g*T*T-2*h))
eq(s.factor(a.subs(p,pback)),2*h/T**2)
eq(s.diff(a,p),g*c*c*J/(J+p*c*c)**2)
sign(s.Rational(19)*144/(s.Rational(83,4)*842)-s.Rational(1,6),False)
al,th,i=s.symbols('alpha theta i',real=True)
for j in (1,-1):
 f=j*s.tan(al)
 qc=P*(s.sin(i)+f*s.cos(i))/(s.cos(th)+f*s.sin(th))
 eq(s.trigsimp(qc-P*s.sin(i+j*al)/s.cos(th-j*al)),0)
N=P*s.cos(i)-P*s.sin(i+al)/s.cos(th-al)*s.sin(th)
eq(s.trigsimp(N),P*s.cos(al)*s.cos(i+th)/s.cos(th-al))
eq(s.simplify(N.subs({i:s.pi/6,al:s.pi/6,th:s.pi/6,P:100})),25*s.sqrt(3))
eq(s.simplify((s.tan(al)*N/(P*s.sin(i))).subs({i:s.pi/6,al:s.pi/4,th:s.pi/4})),(s.sqrt(3)-1)/2)
sign(N.subs({i:s.pi/3,al:s.pi/3,th:s.pi/3}),False)
f=s.symbols('f',positive=True)
E=v0*t-f*g*t*t/2
eq(s.diff(E,t).subs(t,v0/(f*g)),0)
eq(E.subs(t,T).subs(v0,f*g*T),f*g*T*T/2)
weights=[s.Rational(1,4),s.Rational(1,2),s.Rational(1,4)]
eq(sum(weights),1)
eq(sum(w*q for w,q in zip(weights, (0,2,4))),2)
print(f'{n} 项符号或数值回算通过')
