"""Exact/independent checks for mathematical corrections and editorial exercises."""
from fractions import Fraction as F
from math import comb, sqrt, pi, lgamma, log, exp
from sympy import symbols, simplify, diff, integrate, oo
count=0
def ck(condition):
 global count
 assert condition
 count+=1

for m,q,i in [(98,F(2,5),13),(99,F(1,2),14),(149,F(3,5),21),(199,F(3,5),28)]:
 p=1-q
 b=[comb(m,j)*p**(m-j)*q**j for j in range(m+1)]
 k=max(range(m+1),key=b.__getitem__)
 R=F(1)
 for j in range(i):R*=q/p*F(m-k+j+1,k-j)
 ck(R==b[k]/b[k-i])
 ck(R>1)
 ck(sum(b[:k-i+1])<=sum(b[k-i+1:k+1])/(R-1))
 ck(abs(k-(m+1)*q)<=1)
x,t,n,r,d,u,v=symbols('x t n r d u v',positive=True)
from sympy import exp as sexp
ck(simplify(diff(x**n*sexp(-x),x)-sexp(-x)*x**(n-1)*(n-x))==0)
ck(integrate(2*t*sexp(-t**2),(t,0,oo))==1)
ck(simplify(2*t*x/(x-n)-(2*t+2*n*t/(x-n)))==0)
for N in (1,2,5,10,30,100,500,1000):
 ratio=exp(lgamma(N+1)+N-N*log(N)-.5*log(2*pi*N))
 ck(abs(ratio-1)<=1/sqrt(2*pi*N))
ck(simplify(d*(u*u+v*v)-r*r*u-d*((u-r*r/(2*d))**2+v*v-r**4/(4*d*d)))==0)
for D,Y,rad in ((1,0,2),(3,1,2),(-2,8,3),(2,-4,1)):
 U=F(rad*rad*D,D*D+Y*Y);V=F(rad*rad*Y,D*D+Y*Y)
 ck(D*(U*U+V*V)==rad*rad*U)
 ck(rad*rad*U/(U*U+V*V)==D and rad*rad*V/(U*U+V*V)==Y)
print(f'{count} symbolic, exact-rational, and numerical checks passed')
