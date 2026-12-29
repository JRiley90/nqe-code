#!/usr/bin/env python3
"""NQE Claim B, face x=1 -- exact certificate CHECKER (stand-alone; python3 stdlib only, Fractions, no floats).

DEFINITIONS FROZEN HERE (no silent normalisation):
  Face x=1 of the cube: theta=(x,y,z)=(1,y,z), (y,z) in [-1,1]^2.
  q_theta(u) = x u1^2 + (x+y-z) u1 u2 + y u2^2        (u=(u1,u2));  q_theta(e1)=x, q_theta(e2)=y, q_theta(e1-e2)=z.
  f_theta(p,q) = q_theta(p,q) on the simplex  S = {p>=0,q>=0,p+q<=1}.
  W(theta) = sup { int f dmu1 - int f dmu2 : mu1,mu2 probability measures on S with equal barycentre }.
  H = {u : |u1|<=1, |u2|<=1, |u1+u2|<=1}  (hexagon with vertices +-(1,0), +-(0,1), +-(1,-1)).
  M_hex(theta) = max_{u in H} |q_theta(u)|.
  R_hex = 2 W / M_hex.   TARGET (Claim B on this face):  2 W(theta) <= C * M_hex(theta),  C = 12 - 8*sqrt(2).

PROOF OBLIGATIONS CHECKED (all exact in Q(sqrt2)):
  (L1) symmetry lemma: y<->z (T(p,q)=(1-p-q,q)) and x<->y (T(p,q)=(q,p)) are simplex automorphisms that carry the
       hexagon H to itself and send f_theta to f_theta' plus an affine function (W unaffected by affine terms), so W and M_hex
       are invariant under all permutations of (x,y,z); also W(-theta)=W(theta), M_hex(-theta)=M_hex(theta).
       Hence it suffices to cover D = {-1 <= z <= y <= 1} of the face x=1.
  (L0) HOMOGENEITY (stated, not machine-checked): W(t theta)=t W(theta), M_hex(t theta)=t M_hex(theta) for t>0, so
       R_hex is a function of direction; every direction meets the cube surface max(|x|,|y|,|z|)=1 exactly once, and by
       (L1) every cube face is an image of the face x=1.
  (L2) Weak duality: for any affine a(p,q)=a1 p+a2 q, W(theta) <= max_S(f-a) - min_S(f-a)  =: Wbar(theta; a).
  (L3) W is convex in theta (sup of linear functionals) => on a triangle with vertices th_i,
       W(sum lam_i th_i) <= sum lam_i W(th_i)   [function lies BELOW its chord].
  (L4) For u in H, eps=+-1: M_hex(theta) >= eps*q_theta(u), which is AFFINE in theta. Convex combinations of such
       are affine minorants l(theta) <= M_hex(theta).   [M_hex itself is convex; its chord is NOT used.]
  (T)  Per triangle: C*l(th_i) - 2*Wbar_i >= 0 at the three vertices  =>  2W <= C*l <= C*M_hex on the whole triangle.
  (COV) Triangles lie in D, areas sum to area(D), interiors pairwise disjoint  => they tile D.
Statuses: PASS_FACE_X1 | BLOCKED_CERTIFICATE_GAP | FAIL_COUNTEREXAMPLE (only for an exactly verified counterexample record).
Usage: python3 -I nqe_face_x1_check.py cert.json
"""
import sys, json, hashlib
from fractions import Fraction as F

class Q:
    __slots__=("a","b")
    def __init__(s,a=0,b=0): s.a=F(a); s.b=F(b)
    def __add__(s,o): o=c(o); return Q(s.a+o.a,s.b+o.b)
    __radd__=__add__
    def __neg__(s): return Q(-s.a,-s.b)
    def __sub__(s,o): return s+(-c(o))
    def __rsub__(s,o): return c(o)-s
    def __mul__(s,o): o=c(o); return Q(s.a*o.a+2*s.b*o.b,s.a*o.b+s.b*o.a)
    __rmul__=__mul__
    def inv(s):
        n=s.a*s.a-2*s.b*s.b
        if n==0: raise ZeroDivisionError
        return Q(s.a/n,-s.b/n)
    def __truediv__(s,o): return s*c(o).inv()
    def sign(s):
        a,b=s.a,s.b
        if a==0 and b==0: return 0
        if a>=0 and b>=0: return 1
        if a<=0 and b<=0: return -1
        if a>0: return 1 if a*a>2*b*b else -1
        return 1 if 2*b*b>a*a else -1
    def __eq__(s,o): return (s-c(o)).sign()==0
    def __lt__(s,o): return (s-c(o)).sign()<0
    def __le__(s,o): return (s-c(o)).sign()<=0
    def __gt__(s,o): return (s-c(o)).sign()>0
    def __ge__(s,o): return (s-c(o)).sign()>=0
    def tojson(s): return [str(s.a),str(s.b)]
    def __repr__(s): return f"({s.a}+{s.b}*r2)"
def c(x): return x if isinstance(x,Q) else Q(x)
R2=Q(0,1); CC=12-8*R2
def qfrom(j): return Q(F(j[0]),F(j[1]))

def beta(y,z): return 1+y-z            # x=1
def range_on_simplex(y,z,a1,a2):
    """exact (max,min) of g=f_theta-a1 p-a2 q over S, theta=(1,y,z). y,z rational; a1,a2 in Q(sqrt2)."""
    x=Q(1); y=Q(y); b=Q(beta(F(y.a),F(z)))
    a1=c(a1); a2=c(a2)
    g=lambda p,q: x*p*p+b*p*q+y*q*q-a1*p-a2*q
    cand=[(Q(0),Q(0)),(Q(1),Q(0)),(Q(0),Q(1))]
    inopen=lambda t: t.sign()>0 and (1-t).sign()>0
    t=a1/(2*x)
    if inopen(t): cand.append((t,Q(0)))
    if y.sign()!=0:
        t=a2/(2*y)
        if inopen(t): cand.append((Q(0),t))
    A=x-b+y; B=b-2*y-a1+a2
    if A.sign()!=0:
        t=-B/(2*A)
        if inopen(t): cand.append((t,1-t))
    det=4*x*y-b*b
    if det.sign()!=0:
        p=(a1*2*y-b*a2)/det; q=(2*x*a2-b*a1)/det
        if p.sign()>0 and q.sign()>0 and (1-p-q).sign()>0: cand.append((p,q))
    vals=[g(p,q) for p,q in cand]
    mx=vals[0]; mn=vals[0]
    for v in vals[1:]:
        if v>mx: mx=v
        if v<mn: mn=v
    return mx,mn
def wbar(y,z,a1,a2):
    mx,mn=range_on_simplex(y,z,a1,a2); return mx-mn

def m_hex_exact(y,z):
    """exact max_{u in H}|q_theta(u)| for theta=(1,y,z): H boundary = 3 edge pairs (|q| even) -> vertices + edge critical points."""
    x=Q(1); y=Q(y); b=Q(beta(F(y.a),F(z)))
    q=lambda u1,u2: x*u1*u1+b*u1*u2+y*u2*u2
    cand=[(Q(1),Q(0)),(Q(0),Q(1)),(Q(1),Q(-1))]
    # E1: (1,t) t in[-1,0]; E2: (t,-1) t in [0,1]; E3: (t,1-t) t in [0,1]
    inr=lambda t,lo,hi: (t-lo).sign()>=0 and (hi-t).sign()>=0
    # E1: x + b t + y t^2
    if y.sign()!=0:
        t=-b/(2*y)
        if inr(t,Q(-1),Q(0)): cand.append((Q(1),t))
    # E2: x t^2 - b t + y
    t=b/(2*x)
    if inr(t,Q(0),Q(1)): cand.append((t,Q(-1)))
    # E3: x t^2 + b t(1-t) + y (1-t)^2 = (x-b+y)t^2 + (b-2y)t + y
    A=x-b+y
    if A.sign()!=0:
        t=-(b-2*y)/(2*A)
        if inr(t,Q(0),Q(1)): cand.append((t,1-t))
    best=None
    for u1,u2 in cand:
        v=q(u1,u2)
        if v.sign()<0: v=-v
        if best is None or v>best: best=v
    return best

def parse_frac(s): return F(s)
def in_H(u1,u2): return abs(u1)<=1 and abs(u2)<=1 and abs(u1+u2)<=1
def qth(y,z,u): return u[0]*u[0]+(1+y-z)*u[0]*u[1]+y*u[1]*u[1]

# ---- polynomial identity check for symmetry lemma (L1), exact, symbolic in x,y,z,u1,u2 -----------------------------
def padd(P,Q_):
    R=dict(P)
    for k,v in Q_.items():
        R[k]=R.get(k,0)+v
        if R[k]==0: del R[k]
    return R
def pmul(P,Q_):
    R={}
    for k1,v1 in P.items():
        for k2,v2 in Q_.items():
            k=tuple(a+b for a,b in zip(k1,k2)); R[k]=R.get(k,0)+v1*v2
            if R[k]==0: del R[k]
    return R
def pc(v): return {(0,0,0,0,0):F(v)}
def pv(i):
    k=[0]*5; k[i]=1; return {tuple(k):F(1)}
def lemma_symmetry():
    X,Y,Z,U1,U2=[pv(i) for i in range(5)]
    # q_theta(u)=X u1^2+(X+Y-Z)u1u2+Y u2^2
    def qpoly(x,y,z,u1,u2):
        t1=pmul(x,pmul(u1,u1)); t2=pmul(padd(padd(x,y),pmul(pc(-1),z)),pmul(u1,u2)); t3=pmul(y,pmul(u2,u2))
        return padd(padd(t1,t2),t3)
    # T(u) = L u + (1,0), L=[[-1,-1],[0,1]]  : T(p,q)=(1-p-q, q)
    T1=padd(padd(pc(1),pmul(pc(-1),U1)),pmul(pc(-1),U2)); T2=U2
    lhs=qpoly(X,Y,Z,T1,T2)                          # f_theta o T
    rhs=qpoly(X,Z,Y,U1,U2)                          # q_theta' , theta'=(x,z,y)
    d=padd(lhs,pmul(pc(-1),rhs))                    # must be affine in u (degree<=1 in u1,u2)
    ok_aff=all(k[3]+k[4]<=1 for k in d)
    # T permutes simplex vertices (0,0),(1,0),(0,1) -> (1,0),(0,0),(0,1); L permutes hexagon vertices up to sign
    Tm=lambda p,q:(1-p-q,q)
    ok_simplex=sorted([Tm(0,0),Tm(1,0),Tm(0,1)])==sorted([(0,0),(1,0),(0,1)])
    Lm=lambda p,q:(-p-q,q)
    hv={(1,0),(-1,0),(0,1),(0,-1),(1,-1),(-1,1)}
    ok_hex=set(Lm(*v) for v in hv)==hv
    # second generator: swap p<->q, theta -> (y,x,z)
    T1b=U2; T2b=U1
    lhs2=qpoly(X,Y,Z,T1b,T2b); rhs2=qpoly(Y,X,Z,U1,U2)
    d2=padd(lhs2,pmul(pc(-1),rhs2))
    ok2=(len(d2)==0) and sorted([(0,0),(0,1),(1,0)])==sorted([(0,0),(1,0),(0,1)]) and set((v[1],v[0]) for v in hv)==hv
    return ok_aff and ok_simplex and ok_hex and ok2

def main(path):
    raw=open(path,'rb').read(); cert=json.loads(raw)
    report=[]; gaps=[]
    def gap(m): gaps.append(m)
    ok=lemma_symmetry(); report.append(f"(L1) symmetry lemmas y<->z and x<->y (f o T - q_theta' affine; T permutes simplex vertices; hexagon invariant): {'PASS' if ok else 'FAIL'}")
    if not ok: gap("symmetry lemma")
    # vertices
    V={}
    for vid,v in cert["vertices"].items():
        y=parse_frac(v["y"]); z=parse_frac(v["z"])
        if not (-1<=z<=y<=1): gap(f"vertex {vid} outside D"); continue
        a1=qfrom(v["a1"]); a2=qfrom(v["a2"])
        mx,mn=range_on_simplex(y,z,a1,a2)
        V[vid]=(y,z,mx-mn)
    report.append(f"(L2) vertex slab certificates recomputed exactly: {len(V)}")
    # triangles
    tris=[]
    for ti,t in enumerate(cert["triangles"]):
        ids=t["v"]; ell=t["ell"]
        if any(i not in V for i in ids): gap(f"tri {ti}: unknown vertex"); continue
        ws=[parse_frac(e["w"]) for e in ell]
        if any(w<0 for w in ws) or sum(ws)!=1: gap(f"tri {ti}: weights not a convex combination"); continue
        okt=True
        for e in ell:
            u=(parse_frac(e["u"][0]),parse_frac(e["u"][1]))
            if not in_H(*u): gap(f"tri {ti}: u not in H"); okt=False
            if e["eps"] not in (1,-1): gap(f"tri {ti}: eps"); okt=False
        if not okt: continue
        for i in ids:
            y,z,Wb=V[i]
            l=sum(parse_frac(e["w"])*e["eps"]*qth(y,z,(parse_frac(e["u"][0]),parse_frac(e["u"][1]))) for e in ell)
            m=CC*l-2*Wb
            if m.sign()<0: gap(f"tri {ti} vertex {i}: C*l-2*Wbar = {float(m.a)+float(m.b)*2**.5:.3e} <0")
        tris.append([(V[i][0],V[i][1]) for i in ids])
    report.append(f"(T) per-triangle vertex inequalities checked for {len(tris)} triangles")
    # coverage
    area=F(0)
    for A,B,C_ in tris:
        cr=(B[0]-A[0])*(C_[1]-A[1])-(B[1]-A[1])*(C_[0]-A[0]); area+=abs(cr)/2
    report.append(f"(COV) total area = {area} ; area(D) = 2")
    if area!=2: gap(f"area {area} != 2")
    def orient(A,B,C_): return (B[0]-A[0])*(C_[1]-A[1])-(B[1]-A[1])*(C_[0]-A[0])
    def separates(T1,T2):
        s=1 if orient(*T1)>0 else -1
        for i in range(3):
            P,Qp=T1[i],T1[(i+1)%3]
            if all(s*orient(P,Qp,R_)<=0 for R_ in T2): return True
        return False
    from collections import defaultdict
    bk=defaultdict(list)
    for i,T in enumerate(tris):
        xs=[p[0] for p in T]; ys=[p[1] for p in T]
        for gi in range(int((min(xs)+1)*8)-0,int((max(xs)+1)*8)+1):
            for gj in range(int((min(ys)+1)*8)-0,int((max(ys)+1)*8)+1): bk[(gi,gj)].append(i)
    seen=set(); overlaps=0
    for lst in bk.values():
        for a in range(len(lst)):
            for b in range(a+1,len(lst)):
                i,j=lst[a],lst[b]
                if (i,j) in seen: continue
                seen.add((i,j))
                if not (separates(tris[i],tris[j]) or separates(tris[j],tris[i])): overlaps+=1; gap(f"triangles {i},{j} overlap")
    report.append(f"(COV) pairwise interior-disjointness: {len(seen)} candidate pairs tested, overlaps={overlaps}")
    status="PASS_FACE_X1" if not gaps else "BLOCKED_CERTIFICATE_GAP"
    print("\n".join(report))
    print("cert sha256:",hashlib.sha256(raw).hexdigest())
    print("triangles:",len(tris)," vertices:",len(V))
    if gaps:
        print("GAPS (first 10):"); [print("  ",g) for g in gaps[:10]]
    print("STATUS:",status)
    return 0 if not gaps else 1
if __name__=="__main__":
    sys.exit(main(sys.argv[1]))
