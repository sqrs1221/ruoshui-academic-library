"""Independent exact identities and finite numerical examples; not theorem proofs."""
from decimal import Decimal as d, localcontext
from fractions import Fraction as F
import numpy as np
import sympy as S

exact=0
numeric=0
def eq(expr):
    global exact
    assert S.simplify(expr)==0,expr
    exact+=1
x,p,q,e,h,t,k,v=S.symbols('x p q e h t k v',real=True)
eq(S.expand((p-x)*(S.Rational(1,2)-x)-q*x*(S.Rational(1,2)-p+x)-((1-q)*x*x-(p*(1-q)+(1+q)/2)*x+p/2)))
D=d
with localcontext() as ctx:
    ctx.prec=75
    for j in range(1,100):
        pD=D(j)/100
        for eps in [D('0.08'),D('0.25'),D('1'),D('5')]:
            qD=(-2/eps).exp()
            B=pD*(1-qD)+(1+qD)/2
            z=pD/(B+(B*B-2*pD*(1-qD)).sqrt())
            assert max(D(0),pD-D('.5'))<z<min(pD,D('.5'))
            assert abs((pD-z)*(D('.5')-z)-qD*z*(D('.5')-pD+z))<D('1e-67')
            numeric+=2
            if j==50:
                w=(-1/eps).exp()
                assert abs(D('.5')-z-D('.5')*w/(1+w))<D('1e-67')
                numeric+=1
# G4 nonsymmetric kernel directional derivative, using exact rational measures.
rng=np.random.default_rng(110)
for dim in [1,2,3]:
    for _ in range(10):
        A=S.Matrix(rng.integers(-4,5,size=(dim,dim)).tolist())
        B=S.Matrix(rng.integers(-4,5,size=(dim,dim)).tolist())
        X=[S.Matrix(rng.integers(-4,5,size=dim).tolist()) for j in range(3)]
        Z=[S.Matrix(rng.integers(-4,5,size=dim).tolist()) for j in range(3)]
        weights=[S.Rational(1,6),S.Rational(1,3),S.Rational(1,2)]
        mom=sum((w*xx*xx.T for w,xx in zip(weights,X)),S.zeros(dim))
        mat=A.T*mom*B+B.T*mom*A+A*mom*B.T+B*mom*A.T
        Y=[a+t*b for a,b in zip(X,Z)]
        expr=sum(weights[i]*weights[j]*(Y[j].T*A*Y[i])[0]*(Y[j].T*B*Y[i])[0]
                 for i in range(3) for j in range(3))
        eq(S.diff(expr,t).subs(t,0)-sum(w*(zz.T*mat*xx)[0] for w,xx,zz in zip(weights,X,Z)))
        eq(sum(abs(x) for x in mat-mat.T))
# G4 scalar growth; G6 energy identities.
s0=S.symbols('s0',positive=True)
s=s0/(1-8*s0*t)
eq(S.diff(s,t)-8*s*s)
J=S.exp(-4*t)*v
eq(S.diff(J,t)+4*J)
theta=1-S.exp(-2*t)
eq(S.diff(theta,t)-2*(1-theta))
# S2: density duality and marginal validity at known primal/dual optimum.
for m,n in [(2,3),(3,4),(5,2)]:
    for _ in range(30):
        eps=float(rng.uniform(.15,4))
        A=rng.normal(size=(m,n))
        P=np.exp(A);P/=P.sum()
        C=rng.normal(size=(m,n))
        # Construct a model instance with exact exponential stationarity.
        f=rng.normal(size=m);g=rng.normal(size=n)
        C=f[:,None]+g[None,:]-eps*np.log(P)
        a=P.sum(axis=1); b=P.sum(axis=0)
        primal=np.sum(C*P)+eps*np.sum(P*(np.log(P)-1))
        dual=a@f+b@g-eps*np.exp((f[:,None]+g[None,:]-C)/eps).sum()
        assert np.isclose(primal,dual,rtol=2e-12,atol=2e-12)
        numeric+=1
# S4 Gaussian relative-entropy: trace check and positive covariance.
for _ in range(50):
    a,b,eps=rng.uniform(.08,5,size=3)
    z=2*a*b/(np.sqrt(eps**2+4*a*b)+eps)
    assert np.isclose(z*z+eps*z,a*b,rtol=2e-12,atol=2e-12)
    assert np.linalg.eigvalsh([[a,z],[z,b]])[0]>0
    numeric+=2
print(f'{exact} exact symbolic identities; {numeric} finite numerical checks')
