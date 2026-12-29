"""Finite independent checks of selected examples and propositional steps.

These checks do not establish arithmetic representability, compactness, or
the incompleteness theorems; those arguments are verified in the text.
"""
from itertools import product
checks=0
def proven(cond):
    global checks
    assert cond
    checks+=1
def implies(a,b): return not a or b
for a,b,c in product([False,True],repeat=3):
    proven((not (a and b))==((not a) or (not b)))
    proven((not (a or b))==((not a) and (not b)))
    proven((a and (b or c))==((a and b) or (a and c)))
    proven((a or (b and c))==((a or b) and (a or c)))
    proven(implies(implies(a,b) and implies(b,c),implies(a,c)))
    proven(implies(not a,implies(a,b)))
for a,b in product([False,True],repeat=2):
    proven(((a and not b) or (b and not a))==(a!=b))
for n in range(1,6):
    universe=set(range(n))
    subsets=[{i for i in universe if mask>>i&1} for mask in range(1<<n)]
    for initial in subsets:
        F=[B for B in subsets if initial<=B]
        either=all(((B in F) != ((universe-B) in F)) for B in subsets)
        proven(either==(len(initial)==1))
    for C in subsets:
        for x in subsets:
            image={t for s in x for t in universe if s==t and s in C}
            proven(image==C&x)
# A finite ultrafilter is principal. Check the Łoś/equality and representative
# calculations on all binary-element sequences and all three principal choices.
sequences=list(product([0,1],repeat=3))
def eqset(a,b): return {i for i in range(3) if a[i]==b[i]}
for center in range(3):
    for a,b,c in product(sequences,repeat=3):
        U=lambda S: center in S
        proven(implies(U(eqset(a,b)) and U(eqset(b,c)),U(eqset(a,c))))
        ab=tuple(x&y for x,y in zip(a,b))
        ac=tuple(x&y for x,y in zip(a,c))
        proven(implies(U(eqset(b,c)),U(eqset(ab,ac))))
print(f'{checks} exact finite assertions passed')
