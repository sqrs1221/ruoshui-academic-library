"""Cross-check weighted Gaussian, entropy and Radon formulas independently."""
from fractions import Fraction as F
from itertools import product
import math
import numpy as np
rng=np.random.default_rng(124)

def powers(x,p):
    lam,u=np.linalg.eigh((x+x.T)/2)
    z=(np.maximum(lam,0)**p)
    return (u*z)@u.T
def b2(x,y):
    # Singular values give a stable trace square root even for rank-one y.
    nuc=np.linalg.svd(powers(x,.5)@powers(y,.5),compute_uv=False).sum()
    return np.trace(x+y)-2*nuc
def energy(x,weights,ys):
    return sum(w*b2(x,y) for w,y in zip(weights,ys))
runs=steps=0
for j,eta in product(range(12),(.4,.75,1.)):
    W=np.array([.2,.35,.45])
    B=rng.normal(size=(3,2,2))
    cov=[B[0]@B[0].T+.5*np.eye(2), B[1]@B[1].T+.3*np.eye(2),
         np.zeros((2,2)) if j%2 else B[2]@B[2].T+.2*np.eye(2)]
    X=np.eye(2)*.9
    c0=sum(w*np.linalg.det(y)**.25 for w,y in zip(W,cov))
    for _ in range(145):
        S=powers(X,.5); I=powers(X,-.5)
        T=sum(w*I@powers(S@y@S,.5)@I for w,y in zip(W,cov))
        A=(1-eta)*np.eye(2)+eta*T
        residual=np.trace((np.eye(2)-T)@X@(np.eye(2)-T))
        Y=A@X@A
        assert np.linalg.eigvalsh(Y).min()>0
        assert np.linalg.det(Y)**.25+1e-10>=(1-eta)*np.linalg.det(X)**.25+eta*c0
        assert energy(Y,W,cov)<=energy(X,W,cov)-eta*(2-eta)*residual+1e-10
        assert abs(b2(X,Y)-eta**2*residual)<1e-10
        X=Y
        steps+=1
    assert residual<1e-13
    runs+=1
print(f"{runs} Gaussian runs; {steps} determinant, descent and step-length checks")

def h(x):
    return -(x*np.log(x)).sum()
for _ in range(32):
    m,s=4,3
    ww=np.array([.23,.32,.45])
    b=rng.uniform(.1,1,(s,m));b/=b.sum(axis=1,keepdims=True)
    C=rng.uniform(0,1,(s,m,m)); eps=.7
    K=np.exp(-C/eps); u=np.ones((s,m))
    for j in range(100):
        v=b/np.einsum("sij,si->sj",K,u)
        q=np.einsum("sij,sj->si",K,v)
        a=np.exp(ww@np.log(q))
        u=a[None,:]/q
    P=u[:,:,None]*K*v[:,None,:]
    f,g=eps*np.log(u),eps*np.log(v)
    assert np.allclose(ww@f,0,atol=1e-12)
    assert np.allclose(P.sum(axis=2),a[None,:],atol=1e-12)
    assert np.allclose(P.sum(axis=1),b,atol=1e-12)
    KL=np.sum(P*np.log(P/K)-P+K,axis=(1,2))
    dual=ww@(np.sum(g*b,axis=1)-eps*P.sum((1,2))+eps*K.sum((1,2)))
    assert abs(dual-eps*(ww@KL))<1e-11
    g0=rng.dirichlet(np.ones(m)); tau=.3
    normed=(ww@np.sum(P*C,axis=(1,2)))+eps*(ww@np.sum(P*np.log(P/(a[None,:,None]*b[:,None,:])),axis=(1,2)))
    lhs=normed+tau*np.sum(a*np.log(a/g0))
    rhs=ww@np.sum(P*C,axis=(1,2))-eps*(ww@np.array([h(x) for x in P]))+(eps-tau)*h(a)-tau*(a@np.log(g0))+eps*(ww@np.array([h(x) for x in b]))
    assert abs(lhs-rhs)<1e-11
print("32 entropy primal/dual and double-regularization identities")

assert F(1,4)*(F(5,2)-1)**2+F(3,4)*(F(5,2)-3)**2==F(3,4)
assert 2*F(3,10)==F(3,5)
assert 2*F(1,2)!=2*F(1,4)

# Reconstruct the standard bivariate Gaussian from its Gaussian sinogram.
# Integrate signed frequencies and uniformly average angle, using trapezoids.
om=np.linspace(-12,12,30001)
g=abs(om)*np.exp(-om**2/2)
theta=2*np.pi*np.arange(512)/512
for r in (0., .3, .6, 1., 1.3, 2.):
    angular=np.array([np.mean(np.cos(t*r*np.cos(theta))) for t in om])
    rebuilt=np.trapezoid(angular*g,om)/(4*np.pi)
    expected=np.exp(-r*r/2)/(2*np.pi)
    assert abs(rebuilt-expected)<3e-8
print("6 Fourier inversion normalizations; 3 exact examples checked")
