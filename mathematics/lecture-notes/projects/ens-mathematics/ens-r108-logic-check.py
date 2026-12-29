"""Finite checks of the Boolean algebra/example formulas in the revision."""
from itertools import product
from random import Random

def table_formula(table, n, x):
    # Each selected row contributes the conjunction of its coordinate literals.
    return any(all(((r >> i) & 1) == ((x >> i) & 1) for i in range(n))
               for r in range(1 << n) if table >> r & 1)

checks = 0
for n in range(4): # includes empty literal-conjunction and empty disjunction
    for table in range(1 << (1 << n)):
        for x in range(1 << n):
            assert table_formula(table,n,x) == bool(table >> x & 1)
            checks += 1
for n in range(5):
    top=(1<<n)-1
    for a,b in product(range(top+1),repeat=2):
        assert (a^b)&(a|b)==a^b and a^b^(a&b)==a|b
        checks+=2
# A three-element lattice meets the two binary closure tests but fails complements.
B={0,1,3}
assert all(a&b in B and a|b in B for a,b in product(B,repeat=2))
assert 3^1 not in B
# An additive subgroup of F2^2 need not absorb multiplication.
J={0,3}
assert all(a^b in J for a,b in product(J,repeat=2)) and 1&3 not in J
checks+=3
rng=Random(108)
for _ in range(1000):
    n=4
    # Each record is a truth table on the first k variables.
    clauses=[(k:=rng.randrange(n+1),rng.getrandbits(1<<k))
             for _ in range(rng.randrange(10))]
    def valid(x,m):
        return all(table >> (x&((1<<k)-1)) & 1 for k,table in clauses if k<=m)
    T=[{x for x in range(1<<m) if valid(x,m)} for m in range(n+1)]
    for m in range(n):
        assert all((x&((1<<m)-1)) in T[m] for x in T[m+1])
        checks+=len(T[m+1])
    if T[n]:
        x=0
        for m in range(1,n+1):
            x=next(y for y in (x,x|(1<<(m-1)))
                   if any((z&((1<<m)-1))==y for z in T[n]))
        assert x in T[n]
        checks+=1
print(f'{checks} finite comparisons')
