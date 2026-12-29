"""Finite checks for valuation, ball, simple-root and localization examples."""
from fractions import Fraction
from itertools import product
from math import inf, comb
checks=0
def yes(c):
    global checks
    assert c
    checks+=1
def v_int(n,p):
    if n==0:return inf
    k=0
    while n%p==0:
        n//=p;k+=1
    return k
def v(a,p):
    return v_int(a.numerator,p)-v_int(a.denominator,p)
samples={Fraction(n,d) for n in range(-7,8) for d in range(1,6)}
for p in (2,3,5):
    for a,b in product(samples,repeat=2):
        va,vb=v(a,p),v(b,p)
        yes(v(a*b,p)==va+vb)
        yes(v(a+b,p)>=min(va,vb))
        if va!=vb:yes(v(a+b,p)==min(va,vb))
    m=p**3
    balls={frozenset(x for x in range(m) if (x-a)%p**k==0) for k in range(4) for a in range(p**k)}
    for U,V in product(balls,repeat=2):
        yes(not U&V or U<=V or V<=U)
    for a,b in product(range(-6,7),repeat=2):
        if (a-b)%p==0:
            for n in range(1,5):
                yes((a**(p**n)-b**(p**n))%p**(n+1)==0)
for n in range(1,6):
    m=5**n
    roots=[a for a in range(m) if (a*a-6)%m==0]
    yes(len(roots)==2)
    yes({a%5 for a in roots}=={1,4})
    if n==2:yes(roots==[9,16])
yes((2*3)%6==0 and 3%6!=0)
for x,y,z in product(range(-2,3),repeat=3):
    t=x+y
    yes((t+z)**4==sum(comb(4,j)*t**(4-j)*z**j for j in range(5)))
print(f'{checks} selected finite assertions passed')
