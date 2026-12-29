from fractions import Fraction as F
class Q2:
    __slots__=("a","b")
    def __init__(s,a=0,b=0): s.a=F(a); s.b=F(b)
    def _c(o): return o if isinstance(o,Q2) else Q2(o)
    def __add__(s,o): o=Q2._c(o); return Q2(s.a+o.a,s.b+o.b)
    __radd__=__add__
    def __neg__(s): return Q2(-s.a,-s.b)
    def __sub__(s,o): return s+(-Q2._c(o))
    def __rsub__(s,o): return Q2._c(o)-s
    def __mul__(s,o): o=Q2._c(o); return Q2(s.a*o.a+2*s.b*o.b,s.a*o.b+s.b*o.a)
    __rmul__=__mul__
    def inv(s):
        n=s.a*s.a-2*s.b*s.b; assert n!=0; return Q2(s.a/n,-s.b/n)
    def __truediv__(s,o): return s*Q2._c(o).inv()
    def __rtruediv__(s,o): return Q2._c(o)*s.inv()
    def __eq__(s,o): o=Q2._c(o); return s.a==o.a and s.b==o.b
    def __hash__(s): return hash((s.a,s.b))
    def sign(s):
        a,b=s.a,s.b
        if b==0: return (a>0)-(a<0)
        if a==0: return (b>0)-(b<0)
        if a>0 and b>0: return 1
        if a<0 and b<0: return -1
        # opposite signs: compare a^2 vs 2b^2
        if a>0: return 1 if a*a>2*b*b else (-1 if a*a<2*b*b else 0)
        return 1 if 2*b*b>a*a else (-1 if 2*b*b<a*a else 0)
    def __lt__(s,o): return (s-Q2._c(o)).sign()<0
    def __le__(s,o): return (s-Q2._c(o)).sign()<=0
    def __gt__(s,o): return (s-Q2._c(o)).sign()>0
    def __ge__(s,o): return (s-Q2._c(o)).sign()>=0
    def __float__(s): return float(s.a)+float(s.b)*2**.5
    def __repr__(s): return f"({s.a}{'+' if s.b>=0 else '-'}{abs(s.b)}*sqrt2)" if s.b else f"{s.a}"
S2=Q2(0,1)
