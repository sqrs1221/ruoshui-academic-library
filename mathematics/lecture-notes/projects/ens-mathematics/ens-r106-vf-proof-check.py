"""Exact finite tests of the normalized RV_n addition criterion, not a proof.

Use truncated nonnegative integer representatives. For a nonzero represented
class and precision delta, the modulus is p^(v(a)+delta+1).
Only representative classes that are distinguished at this depth are tested.
"""
from itertools import product
checks=0
def assert_eq(a,b):
    global checks
    assert a==b,(a,b)
    checks+=1
def ordp(a,p):
    if a==0:return float('inf')
    k=0
    while a%p==0:
        a//=p;k+=1
    return k
def tag(a,p,delta):
    if a==0:return None
    k=ordp(a,p)
    return k,(a//p**k)%p**(delta+1)
for p,d in [(2,0),(2,1),(2,2),(3,1),(5,1)]:
    N=p**(d+3)
    cls={}
    for a in range(1,N):
        k=ordp(a,p)
        if k>1:continue
        cls.setdefault(tag(a,p,d),a)
    pairs=list(cls.items())
    for (ta,a),(tb,b) in product(pairs,repeat=2):
        # Normalized residue condition is insensitive to choice of lift.
        m=min(ta[0],tb[0]); cut=p**(m+d+1)
        # Realize both summands literally as residues modulo the ambient p-power.
        aa=range(a%p**(ta[0]+d+1),N,p**(ta[0]+d+1))
        bb=range(b%p**(tb[0]+d+1),N,p**(tb[0]+d+1))
        got={(i+j)%N for i in aa for j in bb}
        want={c for c in range(N) if (c-a-b)%cut==0}
        assert_eq(got,want)
        for c in got:
            assert_eq(c%p**m,0)
assert_eq(tag(6,5,1),(0,6))       # 1+5 is not 1 mod 25.
assert_eq(tag(26,5,1),tag(1,5,1)) # 1+25 is 1 mod 25.
assert_eq({(1+(24+25*k))%125 for k in range(5)},{0,25,50,75,100})
print(f'{checks} selected finite assertions passed')
