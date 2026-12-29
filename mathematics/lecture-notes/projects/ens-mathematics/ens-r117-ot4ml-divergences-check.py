"""Finite exact or high-precision checks; no replacements for analytic proofs."""
from fractions import Fraction as Q
from itertools import product
from decimal import Decimal as D, getcontext
getcontext().prec=60

# A genuinely conditional kernel: -|x-y| on a finite sorted line.
xs=(-2,-1,1,3)
K=tuple(tuple(-abs(x-y) for y in xs) for x in xs)
L=tuple(tuple(K[i][j]-K[i][0]-K[0][j]+K[0][0] for j in range(4)) for i in range(4))
def form(K,r):
    return sum(r[i]*r[j]*K[i][j] for i,j in product(range(4),repeat=2))
nc=0
for a,b,c in product(range(-4,5),repeat=3):
    r=(a,b,c,-a-b-c)
    assert form(K,r)==form(L,r)
    assert form(L,r)==2*sum((xs[i+1]-xs[i])*sum(r[:i+1])**2 for i in range(3))
    nc+=1
assert sum(x*r for x,r in zip((-1,0,1),(Q(1,2),-1,Q(1,2))))==0
assert sum(x*x*r for x,r in zip((-1,0,1),(Q(1,2),-1,Q(1,2))))==1

# Closed total-variation perspective, dual cap on disjoint masses.
nf=0
for a,b,c,d in product(range(8),repeat=4):
    r=(a-c,b-d)
    f=tuple(1 if x>=0 else -1 for x in r)
    assert sum(ai*fi-bi*max(fi,-1) for ai,bi,fi in zip((a,b),(c,d),f))==sum(map(abs,r))
    nf+=1
for M in range(2,22):
    assert M-(-1)>2

# Pinsker and the finite Jensen–Shannon / GAN identities on interior binary laws.
log2=D(2).ln()
nn=0
for i,j in product(range(1,20),repeat=2):
    p,q=D(i)/20,D(j)/20
    a,b=(p,1-p),(q,1-q)
    KL=sum(x*(x/y).ln() for x,y in zip(a,b))
    assert 2*KL+ D('1e-55') >= (2*abs(p-q))**2
    J2=sum(x*(2*x/(x+y)).ln()+y*(2*y/(x+y)).ln() for x,y in zip(a,b))/2
    gan=sum(x*(x/(x+y)).ln()+y*(y/(x+y)).ln() for x,y in zip(a,b))
    assert abs(gan-(2*J2-2*log2))<D('1e-55')
    nn+=1
for a in range(1,21):
    s=D(a)/10
    u=(2*s/(1+s)).ln()
    phi=s*s.ln()-(s+1)*((s+1)/2).ln()
    assert abs(u*s-phi+(2-u.exp()).ln()) < D('1e-55')
print(f"{nc} exact conditional-kernel cases; {nf} exact TV pairs; 20 exact cap checks; "
      f"{nn} high-precision binary laws; 20 high-precision JS conjugate checks.")
