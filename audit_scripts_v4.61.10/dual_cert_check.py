"""Exact check of the elementary dual certificate for f = -p^2 - pq + q^2 (master §7.5.4): W(H*) <= 25/64."""
from fractions import Fraction as F
import itertools
f=lambda p,q:-p*p-p*q+q*q
Lp=lambda p,q:-p+F(3,4)*q+F(1,4)
Lm=lambda p,q:-p+F(3,4)*q-F(9,64)
rhs_plus=lambda p,q:(p+q/2-F(1,2))**2+F(5,4)*p*q+F(5,4)*q*(1-p-q)
rhs_minus=lambda p,q:(q-F(3,8))**2+p*(1-p-q)
bad=0
n=16
for i in range(-n,2*n+1):          # identities are polynomial of degree 2: check on a 3x3+ grid, here far more, incl. outside the triangle
    for j in range(-n,2*n+1):
        p,q=F(i,n),F(j,n)
        if Lp(p,q)-f(p,q)!=rhs_plus(p,q): bad+=1
        if f(p,q)-Lm(p,q)!=rhs_minus(p,q): bad+=1
print("identity violations on a 49x49 rational grid (degree-2 polynomials; >=3x3 points would suffice):",bad)
neg=0
for i in range(0,n+1):
    for j in range(0,n+1-i):
        p,q=F(i,n),F(j,n)
        if rhs_plus(p,q)<0 or rhs_minus(p,q)<0: neg+=1
print("nonnegativity violations on Δ2 grid n=16:",neg,"(each term is a square or a product of p,q,1-p-q >= 0)")
print("L+ - L- constant gap =",Lp(F(1,3),F(1,5))-Lm(F(1,3),F(1,5)),"= 25/64:",F(25,64))
print("attainment at (5/16,3/8): W of vertex-7 form from cube_audit is 25/64; here U=Lp(5/16,3/8)?",
      "q-p^2/(1-q) =",F(3,8)-F(25,256)/(1-F(3,8)),"L7=q^2-p =",F(9,64)-F(5,16),"difference =",(F(3,8)-F(25,256)/(1-F(3,8)))-(F(9,64)-F(5,16)))
