"""Independent exact checks of the notes and added worked examples."""
import math
import sympy as s

count = 0
def equal(a, b):
    global count
    assert s.simplify(a-b) == 0, (a, b)
    count += 1
def near(a,b,tol):
    global count
    assert abs(a-b) <= tol, (a,b,tol)
    count += 1

q=s.Rational
A=q(365242264,10**6)
near(float(86400*A/(A+1)), 86164, 0.2)
equal(q(146097,400), q(365)+q(97,400))
equal(q(365)+q(97,400)-q(1,4000), q(36524225,10**5))
near(math.acos(-math.tan(math.radians(45))*math.tan(math.radians(23.5)))*24/math.pi, 15.437, 0.02)
near(24000/111,216,0.25)
equal(q(24000,111)*(112-1),24000)
equal(2*(53*60+48+8)-(32*60+36),3600+15*60+16)
equal(2*(61*60+24+9)-(31*60+31),3600+31*60+35)
equal(q(1,1)/(q(1,27)-q(1,365)),q(9855,338))
p1,p2=s.symbols('P_1 P_2', positive=True)
equal(1/(1/p1-1/p2),p1*p2/(p2-p1))
t,qx,qy,vx,vy=s.symbols('t q_x q_y v_x v_y', real=True)
d=(qx+vx*t)**2+(qy+vy*t)**2
w=vx**2+vy**2
dot=qx*vx+qy*vy
equal(d,w*(t+dot/w)**2+qx*qx+qy*qy-dot**2/w)
equal(s.diff(d,t).subs(t,-dot/w),0)
d0=(2*t-4)**2+9
equal(d0.subs(t,2),9)
equal(d0.subs(t,0),25)
equal(d0.subs(t,4),25)
equal(s.discriminant(d0-9,t),0)
a,b,h,theta,lat=s.symbols('a b h theta lat', real=True)
ev=s.Matrix([0,1,0])
el=s.Matrix([-s.sin(lat),0,s.cos(lat)])
r=s.Matrix([s.cos(lat),0,s.sin(lat)])
earth=s.Matrix([s.sin(theta),s.cos(theta),0])
proj=earth-r*earth.dot(r)
equal(proj.dot(ev),s.cos(theta))
equal(proj.dot(el),-s.sin(lat)*s.sin(theta))
equal(proj.dot(r),0)
equal(q(98,10)/2*(q(101,100)**2-1),q(9849,100000))
g=s.symbols('g', positive=True)
x=b+a*t+g*t*t/2
equal(s.diff(x,t),a+g*t)
equal(s.diff(x,t,2),g)
equal(s.integrate(a+g*t,(t,0,h)),h*(a+(a+g*h))/2)
equal((x-b-a*t).subs(t,h+1)-(x-b-a*t).subs(t,h),g*(2*h+1)/2)
for k in range(4):
 f=t**k
 equal(s.integrate(f,(t,0,h)),h*(f.subs(t,0)+4*f.subs(t,h/2)+f.subs(t,h))/6)
x0=6*t-2*t*t
equal(x0.subs(t,3)-x0.subs(t,0),0)
equal(s.integrate(6-4*t,(t,0,q(3,2)))+s.integrate(4*t-6,(t,q(3,2),3)),9)
print(f'{count} 项符号或数值回算通过')
