from decimal import Decimal as D, getcontext
from fractions import Fraction as Q
from math import factorial, gcd, prod

getcontext().prec = 65
n = Q(2866, 835)
assert gcd(n.numerator, n.denominator) == 1
a = [3, 2, 3, 5, 7, 3]
p, q, u, v = 1, 0, 0, 1
out = []
for z in a:
    p, q, u, v = z*p+u, z*q+v, p, q
    assert abs(p*v-u*q) == 1
    out.append(Q(p,q))
assert out[-1] == n
assert n-out[2] == Q(22,5845)
assert out[3]-n == Q(3,30895) < n-out[2]
assert out[3]-out[2] == Q(1,259)
r = 361
residuals, terms = [], []
while r:
    j, r = divmod(835, r)
    residuals.append(r)
    terms.append(j)
assert residuals == [113,44,43,18,7,2,1,0]
assert 3 + sum(Q((-1)**i, prod(terms[:i+1])) for i in range(len(terms))) == n
assert Q(21,20)**47 < 10 < Q(21,20)**48
assert round(float(Q(20,21)**53),5) == 0.07533
h = D('0.0000001')
k2 = D(2).ln()/(1+h).ln()
k10 = D(10).ln()/(1+h).ln()
assert round(k2,3)==D('6931472.152')
assert round(k10,3)==D('23025852.081')
assert round(D(10).sqrt(),8)==D('3.16227766')
assert round(D(10).sqrt().sqrt(),8)==D('1.77827941')
assert D(10).sqrt().sqrt() < 2 < D(10).sqrt()
assert Q(8,9)/Q(15,16)**2==Q(2048,2025)
for p in (5,7,11):
    assert (factorial(p-1)+1)%p==0
assert Q(32,100)+Q(41,9900)==Q(3209,9900)
print("Historical examples checked: recurrences, exact error, discount, logarithms, tuning, arithmetic.")
