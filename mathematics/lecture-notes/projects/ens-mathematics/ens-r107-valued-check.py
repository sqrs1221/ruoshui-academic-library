"""有限模型核对；不替代文中关于无限赋值域或 ACVF 的证明。"""
from itertools import combinations, product

def powerset(x):
    return [frozenset(c) for i in range(len(x)+1) for c in combinations(x, i)]

X = frozenset(range(8))  # truncated binary valuation tree
balls = {frozenset(x for x in X if x % m == r) for m in (1,2,4,8) for r in range(m)}
cheeses = []
for b in balls:
    for h in powerset(sorted((c for c in balls if c < b), key=lambda s: (len(s),sorted(s)))):
        if any(i & j for i,j in combinations(h,2)):
            continue
        A = b.difference(*h)
        if A: cheeses.append((b,h,A))
checks = 0
for b,H,A in cheeses:
    for d,J,B in cheeses:
        if A & B and d <= b:
            holes = [h for h in H if not h & d] + [h & j for h in H for j in J if h & j]
            assert A | B == b.difference(*holes)
            checks += 1
        if d in H:
            assert A | B == b.difference(*((H-{d}) | J))
            checks += 1

# Finite residue gives a genuine obstruction to the covering argument.
for p in (2,3,5,7,11):
    Y = set(range(p*p))
    classes = [{x for x in Y if x%p==i} for i in range(p)]
    assert all(len(c)==p and c<Y for c in classes)
    assert set.union(*classes)==Y
    assert all(not a&b for a,b in combinations(classes,2))
    checks += 1

# Every relation on two truth bits per sort factors as disjoint rectangles
# by partitioning the left set by its full truth pattern.
for mask in range(1<<16):
    R = {(a,b) for a,b in product(range(4),repeat=2) if mask >> (4*a+b)&1}
    fibers = {a: frozenset(b for b in range(4) if (a,b) in R) for a in range(4)}
    boxes = [({a for a in range(4) if fibers[a]==f},f) for f in set(fibers.values()) if f]
    assert set().union(*(set(product(*box)) for box in boxes))==R and len(boxes)<=4
    checks += 1

# Three ordered value shifts, the last coordinate an infinite-valued kernel.
F = range(-2,3)
for c in product([None,*F],repeat=4):
    values = [(grade,k) for grade,k in zip((0,1,1),c) if k is not None]
    value = min(values,default=(2,0))
    assert (value >= (1,0)) == (c[0] is None and all(k is None or k>=0 for k in c[1:3]))
    assert (value > (1,0)) == (c[0] is None and all(k is None or k>0 for k in c[1:3]))
    checks += 2
print(f'{checks} finite checks')
