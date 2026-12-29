#!/usr/bin/env python3
"""Exact certificate: W(1,0,-1) = C/2, C = 12-8*sqrt2, for f(p,q)=p^2+2pq on the 2-simplex.
W = max over probability measures mu1,mu2 on the simplex with equal barycentre of  int f dmu1 - int f dmu2.
Arithmetic: exact Q(sqrt2) = a+b*sqrt2 with Fractions. No floats in any check."""
from fractions import Fraction as F
class Q:
    def __init__(s,a,b=0): s.a=F(a); s.b=F(b)
    def __add__(s,o): o=c(o); return Q(s.a+o.a,s.b+o.b)
    __radd__=__add__
    def __neg__(s): return Q(-s.a,-s.b)
    def __sub__(s,o): return s+(-c(o))
    def __rsub__(s,o): return c(o)-s
    def __mul__(s,o): o=c(o); return Q(s.a*o.a+2*s.b*o.b,s.a*o.b+s.b*o.a)
    __rmul__=__mul__
    def inv(s): n=s.a*s.a-2*s.b*s.b; return Q(s.a/n,-s.b/n)
    def __truediv__(s,o): return s*c(o).inv()
    def __eq__(s,o): o=c(o); return s.a==o.a and s.b==o.b
    def sign(s):  # exact sign of a+b*sqrt2
        a,b=s.a,s.b
        if a>=0 and b>=0: return 0 if a==0 and b==0 else 1
        if a<=0 and b<=0: return -1
        if a>0: return 1 if a*a>2*b*b else -1   # b<0
        return 1 if 2*b*b>a*a else -1           # a<0,b>0
    def __repr__(s): return f"({s.a}+{s.b}*r2)"
c=lambda x: x if isinstance(x,Q) else Q(x)
r2=Q(0,1); C=12-8*r2
f=lambda p,q: p*p+2*p*q
a1=4-2*r2; a2=6-4*r2          # slab-dual affine a(p,q)=a1 p + a2 q
g=lambda p,q: f(p,q)-a1*p-a2*q
# --- UPPER BOUND: range of g on the simplex is exactly [-C/2, 0] ---
# g has indefinite Hessian [[2,2],[2,0]] => no interior extremum; check three edges (1-D quadratics).
def chk(name,cond): print(("PASS " if cond else "FAIL ")+name); assert cond
t=2-r2
chk("Hessian det = -4 <0 (no interior extremum)", -4<0)
# edge q=0: g=p^2-a1 p, min at p=a1/2=2-r2 (in [0,1]); value
chk("edge q=0 critical p=2-r2 in (0,1)", t.sign()>0 and (1-t).sign()>0)
chk("edge q=0 min g = -C/2", g(t,0)==-(C/2))
chk("edge q=0 endpoints: g(0,0)=0, g(1,0)=-3+2r2 >= -C/2", g(0,0)==0 and (g(1,0)+C/2).sign()>=0)
# edge p=0: g=-a2 q, linear, range [-a2,0]; a2=C/2
chk("edge p=0: g(0,1) = -C/2 (a2 = C/2)", g(0,1)==-(C/2))
# edge p+q=1: g = -p^2 + (4-2r2)p - (6-4r2), concave; max at p=t
h=lambda p: g(p,1-p)
chk("edge p+q=1 is -p^2+(4-2r2)p-(6-4r2): check at 3 points", all(h(Q(x))==-(Q(x)*Q(x))+(4-2*r2)*x-(6-4*r2) for x in (0,1,F(1,3))))
chk("edge p+q=1 max at p=2-r2 equals 0", h(t)==0)
chk("edge p+q=1 endpoints >= -C/2", (h(Q(0))+C/2).sign()>=0 and (h(Q(1))+C/2).sign()>=0)
print("=> max g = 0, min g = -C/2 on simplex => width of f-a is C/2 => W <= C/2 (slab dual).")
# --- LOWER BOUND: explicit measures with equal barycentre ---
tt=Q(1)/r2
O=(Q(0),Q(0)); A=(t,r2-1); B=(Q(0),Q(1)); D=(t,Q(0))
for nm,P in (("O",O),("A",A),("B",B),("D",D)):
    p,q=P; chk(f"{nm} in simplex",p.sign()>=0 and q.sign()>=0 and (1-p-q).sign()>=0)
chk("g(O)=g(A)=0", g(*O)==0 and g(*A)==0)
chk("g(B)=g(D)=-C/2", g(*B)==-(C/2) and g(*D)==-(C/2))
chk("weight t=1/sqrt2 in (0,1)", tt.sign()>0 and (1-tt).sign()>0)
m1=(tt*A[0],tt*A[1])                                   # mu1=(1-t)dO+t dA
m2=(tt*D[0]+(1-tt)*B[0], tt*D[1]+(1-tt)*B[1])          # mu2=(1-t)dB+t dD
chk("barycentres equal", m1[0]==m2[0] and m1[1]==m2[1])
I1=(1-tt)*f(*O)+tt*f(*A); I2=(1-tt)*f(*B)+tt*f(*D)
print("int f dmu1 =",I1," int f dmu2 =",I2," difference =",I1-I2)
chk("difference = C/2 exactly", I1-I2==C/2)
print("=> W >= C/2.  Together: W(1,0,-1) = C/2 = 6-4*sqrt2 EXACTLY (not 25/64).")
print("   M_hex(1,0,-1)=1 per the archive's three-edge reduction (not re-derived here) => 2W/M_hex = C = 12-8*sqrt2 < 25/32.")
