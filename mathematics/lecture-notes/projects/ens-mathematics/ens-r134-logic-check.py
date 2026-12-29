"""Exact finite checks of two boundary examples; not proofs in place of the text."""
from itertools import product
empty=frozenset()
def power(s):
    items=list(s)
    return frozenset(frozenset(v for v,b in zip(items,bits) if b)
                     for bits in product((0,1),repeat=len(s)))
assert len(power(empty))==1
assert len(power(power(empty)))==2

# For a singleton carrier in the language with equality and a nullary P,
# eval returns the truth value under that interpretation of P.
P=('P',)
eq=('eq','x','y')
def val(t,p):
    op,*x=t
    if op=='P': return p
    if op=='eq': return True
    if op=='not': return not val(x[0],p)
    if op=='and': return all(val(y,p) for y in x)
    if op=='exists' or op=='forall': return val(x[1],p)
    raise ValueError(op)

def qe(t):
    op,*x=t
    if op in ('exists','forall'): return qe(x[1])
    if op in ('not','and'): return (op,*(qe(y) for y in x))
    return t

level=[P,eq]
for name in ('x','y','z','w'):
    level=level+[('not',t) for t in level]+[('forall',name,t) for t in level]+[('exists',name,t) for t in level]+[('and',t,P) for t in level]
assert val(P,True) != val(P,False)
for t in level:
    for p in (False,True):
        assert val(t,p)==val(qe(t),p)
print(f'{2*len(level)} finite truth evaluations and two power-set cardinality checks passed')
