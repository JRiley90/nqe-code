"""Claim A (W(p^2-q^2)=6-4sqrt2): exact verification in Q(sqrt2).  No floating point."""
import itertools, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
from q2 import Q2,S2
r=S2-1; r2=r*r
assert r2==Q2(3,-2) and 2*r2==Q2(6,-4) and 2*r==1-r2
f=lambda p,q:p*p-q*q
Lp=lambda p,q:2*r*(p-q)+r2
Lm=lambda p,q:2*r*(p-q)-r2
# polynomial identities (deg<=2 in p,q: exact on a 9x9 rational grid, which exceeds the 6-dim coefficient space)
ok=True
for i,j in itertools.product(range(-4,5),range(-4,5)):
    p,q=F(i,3),F(j,3); s=p+q; d=p-q
    ok&= (Lp(p,q)-f(p,q))==r2+(2*r-s)*d
    ok&= (Lp(q,p)-f(q,p))==(f(p,q)-Lm(p,q))           # reflection identity: T-(p,q)=T+(q,p)
    ok&= (r2-s*(2*r-s))==(s-r)*(s-r)
    ok&= (r2+s*(2*r-s))==(1-s)*(s+r2)
print("identities (residual factorisation, case bounds, reflection):",ok)
# contact points
for P in [(F(1),F(0)),(F(0),r)]:
    p,q=P; print("L+ - f at",P,"=",Lp(p,q)-f(p,q))
# inequality L- <= f <= L+ : exact signs on a rational grid of the triangle (evidence; the proof is the 2-case argument)
bad=0;n=0
N=40
for i in range(N+1):
    for j in range(N+1-i):
        p,q=F(i,N),F(j,N); n+=1
        if Lp(p,q)-f(p,q)<0 or f(p,q)-Lm(p,q)<0: bad+=1
print("exact sign check on",n,"triangle grid points: violations =",bad)
# case argument, checked at its inequality steps: for s in [0,2r]: (2r-s)>=0 and d>=-s; for s in [2r,1]: (2r-s)<=0 and d<=s  (2r<1 verified)
print("2r < 1:",2*r<1)
# primal witness
t=r; u=t/(1+t)
P=[((F(1),F(0)),u),((F(0),t),1-u)]; Q=[((t,F(0)),1-u),((F(0),F(1)),u)]
bar=lambda M:(sum((w*a[0] for a,w in M),Q2(0)),sum((w*a[1] for a,w in M),Q2(0)))
print("mass P,Q:",sum((w for a,w in P),Q2(0)),sum((w for a,w in Q),Q2(0)),"| barycentres equal:",bar(P)==bar(Q),bar(P))
E=lambda M:sum((w*f(*a) for a,w in M),Q2(0))
print("E_P f =",E(P)," E_Q f =",E(Q)," difference =",E(P)-E(Q)," == 6-4sqrt2:",(E(P)-E(Q))==Q2(6,-4))
print("weights nonneg:",u>0 and 1-u>0, " supports in triangle:",all(a[0]>=0 and a[1]>=0 and a[0]+a[1]<=1 for a,w in P+Q))
