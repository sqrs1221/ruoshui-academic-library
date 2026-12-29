"""Selected independent exact checks for the seventh fascicle; requires SymPy."""
import sympy as s
checks=[]
def eq(label,a,b):
    if isinstance(a,s.MatrixBase):
        assert (a-b).applyfunc(lambda t:s.trigsimp(s.simplify(t))).is_zero_matrix,label
    else:
        assert s.trigsimp(s.simplify(a-b))==0,(label,a,b)
    checks.append(label)
x,y,z,t,phi,psi,theta,p,q,r=s.symbols('x y z t phi psi theta p q r',real=True)
a,b,c,A,B,C,h,K=s.symbols('a b c A B C h K', positive=True)
dp,dq,dr,dt,dp1,dp2=s.symbols('p_dot q_dot r_dot theta_dot phi_dot psi_dot',real=True)
def Z(w):return s.Matrix([[s.cos(w),-s.sin(w),0],[s.sin(w),s.cos(w),0],[0,0,1]])
def X(w):return s.Matrix([[1,0,0],[0,s.cos(w),-s.sin(w)],[0,s.sin(w),s.cos(w)]])
def skew(v):
    u,vv,w=v
    return s.Matrix([[0,-w,vv],[w,0,-u],[-vv,u,0]])
R=Z(psi)*X(theta)*Z(phi)
eq('orthogonal rotation',R.T*R,s.eye(3))
eq('positive orientation',R.det(),1)
eq('moving-frame momentum direction',R.T*s.Matrix([0,0,1]),s.Matrix([s.sin(theta)*s.sin(phi),s.sin(theta)*s.cos(phi),s.cos(theta)]))
eq('Euler angle transport',R.T*(R.diff(theta)*dt+R.diff(phi)*dp1+R.diff(psi)*dp2),
   skew([s.cos(phi)*dt+s.sin(phi)*s.sin(theta)*dp2,-s.sin(phi)*dt+s.cos(phi)*s.sin(theta)*dp2,dp1+s.cos(theta)*dp2]))
w=s.Matrix([p,q,r]); Q=s.Matrix([x,y,z]); ww=s.Matrix([dp,dq,dr])
u=w.cross(Q)
eq('rigid point velocity',u,s.Matrix([q*z-r*y,r*x-p*z,p*y-q*x]))
eq('orthogonality',w.dot(u),0)
eq('transport length preservation',u.dot(w.cross(u)),0)
eq('transport acceleration',ww.cross(Q)+w.cross(u),skew(ww)*Q+skew(w)**2*Q)
D=s.diag(A,B,C)
euler=D*ww+w.cross(D*w)
eq('Euler force moments',euler,s.Matrix([A*dp+(C-B)*q*r,B*dq+(A-C)*r*p,C*dr+(B-A)*p*q]))
eq('twice energy integral',w.dot(w.cross(D*w)),0)
eq('squared momentum integral',(D*w).dot(w.cross(D*w)),0)
Qdot=s.Matrix([(B-C)*q*r/A,(C-A)*p*r/B,(A-B)*p*q/C])
eq('torque-free motion',D*Qdot+w.cross(D*w),s.zeros(3,1))
H=w.dot(D*w); J2=(D*w).dot(D*w)
eq('angular velocity recovery p squared',J2-B*H+C*(B-C)*r*r,A*(A-B)*p*p)
eq('angular velocity recovery q squared',A*H-J2-C*(A-C)*r*r,B*(A-B)*q*q)
eq('lower inequality in h,K',J2-C*H,A*(A-C)*p*p+B*(B-C)*q*q)
eq('upper inequality in h,K',A*H-J2,B*(A-B)*q*q+C*(A-C)*r*r)
I=w/s.sqrt(H)
eq('Poinsot ellipsoid point',I.dot(D*I),1)
eq('Poinsot tangent distance squared',1/(D*I).dot(D*I),H/J2)
eq('Poinsot contact velocity',w.cross(I),s.zeros(3,1))
eq('precession reduction',(h-C*r*r)/(K*(1-(C*r/K)**2)),K*(h-C*r*r)/(K*K-C*C*r*r))
eq('cylindrical area projection',s.integrate(x*s.sqrt(a*a-x*x),(x,0,a)),a**3/3)
eq('sphere upper region first term',s.integrate(x*(a*a-x*x)**s.Rational(3,2)/(2*a*a),(x,0,a)),a**3/10)
eq('sphere upper region arccos term',a**3/18+a**3/3,s.Rational(7,18)*a**3)
eq('sphere integration sum',a**3/10+a**3/18+a**3/3,s.Rational(22,45)*a**3)
eq('cylinder clipping residual',s.integrate(s.sqrt(a*x)*(a-x),(x,0,a)),s.Rational(4,15)*a**3)
eq('sphere exterior',s.Rational(22,45)*a**3-s.Rational(4,15)*a**3,s.Rational(2,9)*a**3)
eq('parabola area',s.integrate(s.sqrt(x),(x,0,a*a)),s.Rational(2,3)*a**3)
eq('Gaussian first quadrant volume',s.pi/2*s.integrate(x*s.exp(-x*x),(x,0,s.oo)),s.pi/4)
for j in range(6):
    eq(f'Gaussian derived moment {j}',(-1)**j*s.diff(s.sqrt(s.pi/a),a,j),s.gamma(s.Rational(1,2)+j)/a**(s.Rational(1,2)+j))
for n in range(1,8):
    eq(f'finite alternating expansion {n}',sum((-x)**j for j in range(n))+(-x)**n/(1+x),1/(1+x))
eq('Schwarz lantern coarse-height limit',s.limit(2*t*a*s.sin(s.pi/t)*s.sqrt(b*b+t*t*a*a*(1-s.cos(s.pi/t))**2),t,s.oo),2*s.pi*a*b)
eq('Schwarz lantern thin-height limit',s.limit(2*t*a*s.sin(s.pi/t)*s.sqrt(b*b+t**4*a*a*(1-s.cos(s.pi/t))**2),t,s.oo),2*s.pi*a*s.sqrt(b*b+a*a*s.pi**4/4))
eq('ring-torus volume',s.integrate(4*s.pi*(b+x)*s.sqrt(a*a-x*x),(x,-a,a)),2*s.pi**2*b*a*a)
print(f'{len(checks)} selected exact assertions passed')
