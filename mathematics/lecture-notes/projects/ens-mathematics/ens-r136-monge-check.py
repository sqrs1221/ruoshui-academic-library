"""Exact supplementary checks, not a substitute for the proofs in the book."""
from fractions import Fraction as Q
from itertools import product

def dsq(x, y):
    return sum((a-b)**2 for a,b in zip(x,y))

for r in (2, 3, 4):
    n = r*r-5
    expected = [z for z in range(-r,r+1) if z*z == n]
    actual = [z for z in range(-r,r+1)
              if all(dsq((2,1,z), c)==r*r
                     for c in ((0,0,0), (4,0,0), (0,2,0)))]
    assert actual == expected
assert all(dsq((2,1,z), c)==9 for z in (-2,2)
           for c in ((0,0,0), (4,0,0), (0,2,0)))

# Test restitution of all exhibited perpendicular pairs for rational slopes.
for a,m in product((Q(1,3),Q(1),Q(5,2)),[Q(i,3) for i in range(-12,13) if i]):
    n=-1/m
    y=-a*m+a/m
    assert y==(-a)*n+a/n
    for k in (m,n):
        x0=a/(k*k)
        y0=2*a/k
        assert y0*y0==4*a*x0 and y0==k*x0+a/k

# Orthogonal cylinders: check eight points and both boundary descriptions.
for x,y,z in product((-1,1), repeat=3):
    assert y*y+z*z==z*z+x*x==x*x+y*y==2
for x,y in product((-1,1), repeat=2):
    assert y*y==x*x==1 and x*x+y*y==2
assert Q(1)+1-3<0

# Half-turn around the common perpendicular of the axes:
# use rational cos(theta), sin(theta) on the unit circle.
for x,y,z,d in product(range(-2,3),repeat=4):
    a,b=Q(3,5),Q(4,5)
    def signatures(x,y,z):
        return (x*x+y*y,(a*x-b*z)**2+(y-d)**2)
    assert signatures(x,y,z)==signatures(-x,y,-z)

for u,v in product((Q(-2),Q(-1,2),Q(0),Q(1,3),Q(3)),repeat=2):
    # X_u=(1,0,v), X_v=(0,1,u); second derivatives 0,(0,0,1),0.
    E,F,G=1+v*v,u*v,1+u*u
    area2=1+u*u+v*v
    assert E*G-F*F==area2
    assert -(1/area2)/(E*G-F*F)==-1/area2**2
print("Exact checks passed: equidistance, parabola tangencies, cylinders, half-turn, saddle.")
