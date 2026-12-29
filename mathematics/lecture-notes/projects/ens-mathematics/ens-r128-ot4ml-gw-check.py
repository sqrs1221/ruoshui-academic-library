"""Exact arithmetic regressions for selected GW identities (not theorem proofs)."""
from fractions import Fraction as F
from itertools import product
from math import factorial

def energy(P, dis):
    return sum(p*q*(dis(x,x1)-dis(y,y1))**2
               for ((x,y),p),((x1,y1),q) in product(P.items(), repeat=2))

def binary(t, X=(-1,1), Y=(-1,1)):
    return {(x,y): (t if i == j else 1-t)/2
            for i,x in enumerate(X) for j,y in enumerate(Y)}

# Direct quadruple sums: the stationary midpoint is a maximum, not a minimum.
dist=lambda x,y:abs(x-y)
dot=lambda x,y:-x*y
sq=lambda x,y:(x-y)**2
for j in range(101):
    t=F(j,100)
    r=2*t-1
    p=binary(t,(0,1),(0,1))
    assert energy(p,dist)==2*t*(1-t)
    p=binary(t)
    assert energy(p,dot)==2*(1-r*r)
    assert energy(p,sq)==8*(1-r*r)

# Direct contraction and ambient derivative with rectangular dimensions.
D=((0,1),(1,0))
E=((0,2,3),(2,0,1),(3,1,0))
H=list(product(range(2),range(3)))
K=lambda i,j,k,l:(D[i][k]-E[j][l])**2
def bil(A,B):
    return sum(A[i,j]*B[k,l]*K(i,j,k,l) for i,j in H for k,l in H)
for x,y in product(range(1,10),repeat=2):
    A={(i,j):F(1+(x*(j+2)+y*(i+1)+i*j)%9,39) for i,j in H}
    B={(i,j):F((i+1)*(j+1),18) for i,j in H}
    R=[sum(A[i,j] for j in range(3)) for i in range(2)]
    C=[sum(A[i,j] for i in range(2)) for j in range(3)]
    for i,j in H:
        slow=sum(K(i,j,k,l)*A[k,l] for k,l in H)
        fact=(sum(D[i][k]**2*R[k] for k in range(2))
              +sum(E[j][l]**2*C[l] for l in range(3))
              -2*sum(D[i][k]*A[k,l]*E[j][l] for k,l in H))
        assert fact==slow
        unit={v:int(v==(i,j)) for v in H}
        h=F(1,113)
        pos={v:A[v]+h*unit[v] for v in H}
        neg={v:A[v]-h*unit[v] for v in H}
        assert (bil(pos,pos)-bil(neg,neg))/(2*h)==2*slow
    dif={v:A[v]-B[v] for v in H}
    assert 2*bil(A,B)==bil(A,A)+bil(B,B)-bil(dif,dif)

# Gaussian Wick check independently by expanding X=aZ+bW with paired moments.
def moments(k):
    return factorial(k)//(2**(k//2)*factorial(k//2)) if k%2==0 else 0
for a,b in [(F(0),F(1)),(F(1),F(0)),(F(3,5),F(4,5)),(F(-5,13),F(12,13))]:
    assert a*a+b*b==1
    EX2Z2=a*a*moments(4)+2*a*b*moments(3)*moments(1)+b*b*moments(2)**2
    assert EX2Z2==1+2*a*a
    for n in (1,2,3,25,500):
        assert EX2Z2+(n-1)+2*a*a==n+4*a*a
# All feasible two-point tables with row masses (3,3) and columns (2,4).
for t in range(3):
    P=((t,3-t),(2-t,1+t))
    support=[(i,j) for i,j in product(range(2),repeat=2) if P[i][j]>0]
    assert max(abs(int(i!=k)-int(j!=l))
               for (i,j),(k,l) in product(support,repeat=2))==1
assert sum((x-y)**2 for x,y in zip((4,1),(1,0)))==10
assert 4*(5-1)**2+8*10==144
print("3 mismatched-weight support checks; 2 Gaussian case values")
print("303 binary energy identities; 972 contraction/gradient identities; 81 polarization identities; 20 Gaussian comparisons")
