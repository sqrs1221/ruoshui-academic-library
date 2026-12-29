"""Exact finite and high-precision spot checks for the Chapter 8 edition."""
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from itertools import product
getcontext().prec=65
tiny=D('1e-58')

def kl(p,q):
    return sum((x*(x/y).ln() if x else D(0))-x+y for x,y in zip(p,q))

def osc(v):
    return max(v)-min(v)

# Positive scaling, gauge, normalized entropy, and tilted reference shift.
for i in range(1,81):
    k=F(i,83)
    P=(1/(2*(1+k)), k/(2*(1+k)), k/(2*(1+k)), 1/(2*(1+k)))
    assert P[0]+P[1]==P[2]+P[3]==P[0]+P[2]==P[1]+P[3]==F(1,2)
    scale=(2*(1+k))**-1
    assert tuple(5*e*scale/5 for e in (1,k,k,1))==P
    pd=tuple(D(x.numerator)/D(x.denominator) for x in P)
    kd=D(k.numerator)/D(k.denominator)
    cost=-kd.ln()*(pd[1]+pd[2])
    R=(D(1)/4,)*4
    T=(R[0],kd*R[1],kd*R[2],R[3])
    V=cost+kl(pd,R)
    assert abs(V-(D(2)/(1+kd)).ln())<tiny
    assert abs(V-(kl(pd,T)+1-sum(T)))<tiny

# Quantitative oscillation bound for the log-domain weighted transforms.
def soft(K,b,g):
    return tuple(-sum(k*w*x.exp() for k,w,x in zip(row,b,g)).ln() for row in K)
checks=0
args=[tuple(map(D,v)) for v in product(range(-2,3),repeat=2)]
for flat in product(range(1,4),repeat=4):
    K=(tuple(map(D,flat[:2])),tuple(map(D,flat[2:])))
    kap=D(min(flat))/D(max(flat))
    b=(D(1)/3,D(2)/3)
    for v,w in zip(args,args[::-1]):
        sv,sw=soft(K,b,v),soft(K,b,w)
        assert osc(tuple(x-y for x,y in zip(sv,sw))) <= (1-kap)*osc(tuple(x-y for x,y in zip(v,w)))+tiny
        checks+=1

# The next scaling enforces a different marginal, not both.
K=((F(1),F(1)),(F(1),F(2)))
a=(F(1,2),F(1,2)); b=a
u=tuple(x/sum(row) for x,row in zip(a,K))
v=tuple(b[j]/sum(K[i][j]*u[i] for i in range(2)) for j in range(2))
P=tuple(tuple(u[i]*K[i][j]*v[j] for j in range(2)) for i in range(2))
assert tuple(map(sum,zip(*P)))==b and tuple(map(sum,P))!=a
# Zero-mass extension and support-restricted soft minimum.
for z in range(-10,11):
    assert min(val for val,weight in ((z,0),(9,1)) if weight)==9
    assert sum(w*k for w,k in zip((0,1),(F(3),F(7))))==7
print(f"80 exact 2×2 plans with 80 high-precision values; {checks} high-precision contraction probes; "
      "1 exact half-step check; 21 exact zero-weight support cases.")
