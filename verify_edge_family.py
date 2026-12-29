"""Edge family H_z=(x,y,z)=(1,-1,z), f_z = p^2 - z pq - q^2.  Exact verification in Q(sqrt2) of:
 (1) T-(p,q) - z0*pq >= 0 on the triangle, z0 = 2r^2 = 6-4sqrt2 (r = sqrt2-1), via an explicit completed-square identity + case split;
 (2) hence W(f_z) = 6-4sqrt2 exactly for |z| <= z0  (same slab planes as for z=0; witness atoms lie on the axes, where pq=0);
 (3) chord inequality: for z in [z0,1], convexity of z->W(H_z) with W(z0)=6-4sqrt2, W(1)=25/64 gives W <= (6-4sqrt2)(1+z^2/4).
No floating point."""
import sys,os,itertools
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
from q2 import Q2,S2
r=S2-1; r2=r*r; z0=2*r2; c=2*r2
assert z0==Q2(6,-4) and 2*r==1-r2
Tm=lambda p,q:(p*p-q*q)-2*r*(p-q)+r2          # = f - L-
# (1a) completed-square identity: with s=p+q, d=p-q, d*=(2r-s)/r^2, g(s)=2r^4-r^4 s^2-(2r-s)^2
def Phi(p,q): return Tm(p,q)-z0*p*q
def g(s): return 2*r2*r2-r2*r2*s*s-(2*r-s)*(2*r-s)
ok=True
for i,j in itertools.product(range(-5,6),range(-5,6)):
    p,q=F(i,4),F(j,4); s=p+q; d=p-q; ds=(2*r-s)/r2
    ok&= Phi(p,q)==(r2/2)*(d-ds)*(d-ds)+g(s)/(2*r2)
print("(1a) identity  T- - z0*pq = (r^2/2)(d-d*)^2 + g(s)/(2r^2):",ok)
# (1b) g(s) = (1+r^4)(1-s)(s-s'),  s' = (4r^2-2r^4)/(1+r^4); need s' < 1/sqrt2 and 1/sqrt2 = s_B = 2r/(1+r^2)
r4=r2*r2; sp=(4*r2-2*r4)/(1+r4); sB=2*r/(1+r2); inv_s2=S2/2
okg=all(g(F(k,7))==(1+r4)*(1-F(k,7))*(F(k,7)-sp) for k in range(-9,10))
print("(1b) g(s)=(1+r^4)(1-s)(s-s'):",okg," | s_B == 1/sqrt2:",sB==inv_s2," | s' < 1/sqrt2:",sp<inv_s2, "| g(1)=0:",g(Q2(1))==0)
# (1c) case A: s<=s_B: d*>=s, Phi convex in d with minimum beyond d=s, so Phi >= Phi|_{d=s} = (s-r)^2
okA=True
for k in range(0,8):
    s=F(k,8)
    if s<=sB:
        okA&= (2*r-s)/r2>=s
        # Phi at d=s (q=0,p=s): T-(s,0)-0 = s^2-2r s + r^2 = (s-r)^2
        okA&= Tm(s,F(0))-z0*s*F(0)==(s-r)*(s-r)
print("(1c) case A (s<=1/sqrt2): d*>=s and Phi(d=s)=(s-r)^2 >=0:",okA)
# case B: s in [s_B,1]: d* in [-s,s] and Phi >= g(s)/(2r^2) >= 0 because s>=s_B>s' and s<=1
okB=True
for k in range(0,9):
    s=sB+(1-sB)*Q2(F(k,8))
    okB&= (-s<= (2*r-s)/r2 <= s) and g(s)>=0
print("(1d) case B (1/sqrt2<=s<=1): d* in [-s,s] and g(s)>=0 (checked on 9 points; follows from (1b)):",okB)
# exact sign check of Phi on the triangle grid (evidence)
bad=0;N=48
for i in range(N+1):
    for j in range(N+1-i):
        if Phi(F(i,N),F(j,N))<0: bad+=1
print("(1e) exact sign check Phi>=0 on triangle grid N=48: violations =",bad)
# (2) same slab planes: for 0<=z<=z0:  L+ - f_z = T+ + z pq >= 0 (pq>=0);  f_z - L- = T- - z pq >= T- - z0 pq >= 0.
Tp=lambda p,q:r2+2*r*(p-q)-p*p+q*q
print("(2) T+(p,q)=T-(q,p):",all(Tp(F(i,3),F(j,3))==Tm(F(j,3),F(i,3)) for i in range(-3,4) for j in range(-3,4)))
# witness atoms on axes => E f_z = E f_0 (pq=0) => difference 6-4sqrt2 (verify_hex_witness.py), so W(H_z)=6-4sqrt2 for |z|<=z0
u=r/(1+r); atoms=[(F(1),F(0)),(F(0),r),(r,F(0)),(F(0),F(1))]
print("(2) witness atoms all on the axes (p*q=0):",all(a[0]*a[1]==0 for a in atoms))
# (3) chord: target(z)-chord(z) = (c/4) z^2 - m (z-z0), m=(25/64-c)/(1-z0). Global min of this convex quadratic is m*z0 - m^2/c; positive iff c*z0 > m
m=(Q2(F(25,64))-c)/(1-z0)
print("(3) m =",float(m)," c*z0 > m (so target-chord>0 for all z):",(c*z0)>m, "| margin c*z0-m =",float(c*z0-m))
print("    convex quadratic min value m*z0-m^2/c =",float(m*z0-m*m/c)," (>0)")
