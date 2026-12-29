#!/usr/bin/env python3
"""NQE Section 51 -- exact verification that inf J = 25/64 for the sign-variant targets, under the
Section 51 canonical specification.  Standard library only (fractions); no floating point anywhere.

SPECIFICATION CHECKED (copied from Section 51.1 / 51.5.1 of the v4.61.8 candidate):
  v0=(1,p,q,p^2,pq,q^2), v=(1,p,q);  Phi_R = v0' S0 v0 + p v'S1 v + q v'S2 v + (1-p-q) v'S3 v   (R in {P,Q})
  every S_i^R symmetric PSD;  Phi_P + eta_P + lam*p + mu*q = -f ;  Phi_Q + eta_Q - lam*p - mu*q = f ;
  f = alpha p^2 + beta pq + gamma q^2 ;  J = -eta_P - eta_Q = Phi_P + Phi_Q.
SCOPE: this script verifies (a) the two named targets (-1,1,1) and (1,1,-1), and (b) every member of their
symmetry orbit under the 6 simplex automorphisms x the sign flip f->-f.  It does NOT address the full
admissible (alpha,beta,gamma) problem, the historical generator, or governance gates R0-R3.
Exit code 0 iff every assertion holds.
"""
import itertools, sys, hashlib
from fractions import Fraction as F
H=F

# ---------- exact polynomials in (p,q): dict {(i,j): coeff} ----------
def cl(a): return {k:v for k,v in a.items() if v!=0}
def add(*ps):
    r={}
    for a in ps:
        for k,v in a.items(): r[k]=r.get(k,0)+v
    return cl(r)
def sc(a,c): return cl({k:v*c for k,v in a.items()})
def mul(a,b):
    r={}
    for (i,j),u in a.items():
        for (k,l),v in b.items(): r[(i+k,j+l)]=r.get((i+k,j+l),0)+u*v
    return cl(r)
ONE={(0,0):F(1)}; P_={(1,0):F(1)}; Q_={(0,1):F(1)}; R_=add(ONE,sc(P_,-1),sc(Q_,-1))
B3=[ONE,P_,Q_]; B6=[ONE,P_,Q_,mul(P_,P_),mul(P_,Q_),mul(Q_,Q_)]
def quadform(S,basis):
    t={}
    for i in range(len(S)):
        for j in range(len(S)):
            if S[i][j]!=0: t=add(t,sc(mul(basis[i],basis[j]),S[i][j]))
    return t
def Phi(blocks):
    S0,S1,S2,S3=blocks
    return add(quadform(S0,B6),mul(P_,quadform(S1,B3)),mul(Q_,quadform(S2,B3)),mul(R_,quadform(S3,B3)))
def show(poly):
    if not poly: return "0"
    names={(0,0):"1",(1,0):"p",(0,1):"q",(2,0):"p^2",(1,1):"pq",(0,2):"q^2"}
    order=[(0,0),(1,0),(0,1),(2,0),(1,1),(0,2)]
    return " + ".join(f"({poly[k]})*{names[k]}" for k in order if k in poly)
def pmat(S): return "\n".join("    ["+", ".join(f"{str(x):>8}" for x in r)+"]" for r in S)

# ---------- PSD certificates (exact) ----------
def rank_one_cert(S):
    """Return (c,w) with S == c*w*w^T, c>0 rational, or None."""
    n=len(S); k=next((i for i in range(n) if S[i][i]!=0),None)
    if k is None: return (F(0),[F(0)]*n) if all(x==0 for r in S for x in r) else None
    c=S[k][k]; w=[S[k][j]/c for j in range(n)]
    ok=c>0 and all(S[i][j]==c*w[i]*w[j] for i in range(n) for j in range(n))
    return (c,w) if ok else None
def ldl_cert(S):
    """Exact LDL^T for a PSD matrix (zero pivot => its row/col must vanish).  Returns (L,D) or None."""
    n=len(S); A=[r[:] for r in S]; L=[[F(int(i==j)) for j in range(n)] for i in range(n)]; D=[F(0)]*n
    for k in range(n):
        D[k]=A[k][k]
        if D[k]<0: return None
        if D[k]==0:
            if any(A[i][k]!=0 for i in range(k+1,n)): return None
            continue
        for i in range(k+1,n):
            L[i][k]=A[i][k]/D[k]
            for j in range(k+1,n): A[i][j]-=L[i][k]*A[k][j]
    rec=[[sum(L[i][m]*D[m]*L[j][m] for m in range(n)) for j in range(n)] for i in range(n)]
    return (L,D) if rec==[list(map(F,r)) for r in S] else None
def minors_nonneg(S):
    def det(M):
        M=[r[:] for r in M]; n=len(M); d=F(1)
        for c in range(n):
            p=next((r for r in range(c,n) if M[r][c]!=0),None)
            if p is None: return F(0)
            if p!=c: M[c],M[p]=M[p],M[c]; d=-d
            d*=M[c][c]
            for r in range(c+1,n):
                f=M[r][c]/M[c][c]; M[r]=[a-f*b for a,b in zip(M[r],M[c])]
        return d
    n=len(S); cnt=0
    for r in range(1,n+1):
        for I in itertools.combinations(range(n),r):
            cnt+=1
            if det([[S[i][j] for j in I] for i in I])<0: return False,cnt
    return True,cnt

# ---------- NATIVE CERTIFICATE (frozen full-entry literals), target f0=(-1,-1,1), J=25/64 ----------
def Z(n): return [[F(0)]*n for _ in range(n)]
def embed6(M3):
    S=Z(6)
    for i in range(3):
        for j in range(3): S[i][j]=F(M3[i][j])
    return S
f=lambda s:[[F(x) for x in r] for r in s]
S0P=embed6(f([["1/4","-1/2","-1/4"],["-1/2","1","1/2"],["-1/4","1/2","1/4"]]))
S1P=f([["0","0","0"],["0","0","0"],["0","0","5/4"]])
S2P=f([["5/4","0","-5/4"],["0","0","0"],["-5/4","0","5/4"]])
S3P=f([["0","0","0"],["0","0","0"],["0","0","5/4"]])
S0Q=embed6(f([["81/640","0","-27/80"],["0","0","0"],["-27/80","0","9/10"]]))
S1Q=f([["841/640","-29/20","-87/80"],["-29/20","8/5","6/5"],["-87/80","6/5","9/10"]])
S2Q=f([["9/640","0","-3/80"],["0","0","0"],["-3/80","0","1/10"]])
S3Q=f([["9/640","-3/20","-3/80"],["-3/20","8/5","2/5"],["-3/80","2/5","1/10"]])
NATIVE_P=(S0P,S1P,S2P,S3P); NATIVE_Q=(S0Q,S1Q,S2Q,S3Q)
NAMES=["S0","S1","S2","S3"]
# cross-check the literals against their rank-one factor form (as built in the archive's embed_test.py)
def outer(a,s=1): return [[F(s)*F(x)*F(y) for y in a] for x in a]
pad=lambda a:[F(x) for x in a]+[F(0)]*(6-len(a))
assert S0P==outer(pad(["1/2","-1","-1/2"]))
assert S1P==outer([0,0,1],F(5,4)) and S2P==outer([1,0,-1],F(5,4)) and S3P==outer([0,0,1],F(5,4))
assert S0Q==outer(pad(["-3/8","0","1"]),F(9,10))
assert S1Q==outer(["29/24","-4/3","-1"],F(9,10)) and S2Q==outer(["-3/8","0","1"],F(1,10)) and S3Q==outer(["-3/8","4","1"],F(1,10))

# ---------- affine simplex automorphisms ----------
COORD=[P_,Q_,R_]
def subs(poly,Tp,Tq):
    r={}
    for (i,j),c in poly.items():
        t=ONE
        for _ in range(i): t=mul(t,Tp)
        for _ in range(j): t=mul(t,Tq)
        r=add(r,sc(t,c))
    return r
def span_coeffs(poly,basis):
    keys=[next(iter(b)) for b in basis]
    assert set(poly)<=set(keys),"polynomial outside span"
    return [poly.get(k,F(0)) for k in keys]
def tr(M): return [list(r) for r in zip(*M)]
def mm(A,B): return [[sum(A[i][k]*B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
def pullback(blocks,Tp,Tq):
    """Gram blocks of Phi o T, where T=(Tp,Tq) is a permutation of the barycentric coordinates (p,q,r)."""
    S0,S1,S2,S3=blocks
    M0=[span_coeffs(subs(b,Tp,Tq),B6) for b in B6]; M1=[span_coeffs(subs(b,Tp,Tq),B3) for b in B3]
    t=lambda S,M: mm(tr(M),mm(S,M))
    new={}
    for k,Sk in enumerate((S1,S2,S3)):
        w=subs(COORD[k],Tp,Tq)
        nm=next(n for n,ref in (("p",P_),("q",Q_),("r",R_)) if w==ref)
        new[nm]=t(Sk,M1)
    return (t(S0,M0),new["p"],new["q"],new["r"])

# ---------- the master check: Section 51 identities, PSD, objective ----------
def check_certificate(label,f_poly,PB,QB,verbose=True):
    out=[]
    for side,B in (("P",PB),("Q",QB)):
        for nm,S in zip(NAMES,B):
            n=len(S); assert all(len(r)==n for r in S) and all(S[i][j]==S[j][i] for i in range(n) for j in range(n)),"not symmetric"
            ok,cnt=minors_nonneg(S); assert ok,f"{side}-{nm} has a negative principal minor"
            r1=rank_one_cert(S); ld=ldl_cert(S); assert ld is not None,f"{side}-{nm} LDL fails"
            out.append((side,nm,S,r1,ld,cnt))
    PhiP,PhiQ=Phi(PB),Phi(QB)
    tot=add(PhiP,PhiQ); assert set(tot)<={(0,0)},"Phi_P+Phi_Q not constant"
    J=tot.get((0,0),F(0))
    # multiplier derivation: solve the two identities for (eta_P,eta_Q,lam,mu) exactly
    eP=add(PhiP,f_poly)               # = -(eta_P + lam p + mu q)
    eQ=add(PhiQ,sc(f_poly,-1))        # = -(eta_Q - lam p - mu q)
    assert set(eP)<={(0,0),(1,0),(0,1)} and set(eQ)<={(0,0),(1,0),(0,1)},"residual not affine"
    etaP=-eP.get((0,0),F(0)); lam=-eP.get((1,0),F(0)); mu=-eP.get((0,1),F(0))
    etaQ=-eQ.get((0,0),F(0)); assert eQ.get((1,0),F(0))==lam and eQ.get((0,1),F(0))==mu,"lam/mu inconsistent"
    aff=add(sc(P_,lam),sc(Q_,mu))
    res1=add(PhiP,{(0,0):etaP},aff,f_poly); res2=add(PhiQ,{(0,0):etaQ},sc(aff,-1),sc(f_poly,-1))
    assert res1=={} and res2=={},"identity residual nonzero"
    assert -etaP-etaQ==J
    if verbose:
        print(f"\n--- {label} ---")
        for side,nm,S,r1,ld,cnt in out:
            print(f"  block {nm}^{side}  ({len(S)}x{len(S)}), all {cnt} principal minors >= 0")
            print(pmat(S))
            if r1: print(f"    PSD certificate: S = c * w w^T,  c={r1[0]},  w={[str(x) for x in r1[1]]}")
            else: print("    PSD certificate: LDL^T (see script), D="+str([str(x) for x in ld[1]]))
        print("  Phi_P =",show(PhiP)); print("  Phi_Q =",show(PhiQ))
        print("  Phi_P + Phi_Q =",show(tot))
        print("  f     =",show(f_poly))
        print(f"  multipliers (eta_P,eta_Q,lam,mu) = ({etaP}, {etaQ}, {lam}, {mu}),  J = -eta_P-eta_Q = {J}")
        print("  identity 1:  Phi_P + eta_P + lam p + mu q + f   coefficient-by-coefficient:")
        for k,nmk in (((0,0),"1"),((1,0),"p"),((0,1),"q"),((2,0),"p^2"),((1,1),"pq"),((0,2),"q^2")):
            a=PhiP.get(k,F(0)); b=etaP if k==(0,0) else lam if k==(1,0) else mu if k==(0,1) else F(0); c=f_poly.get(k,F(0))
            print(f"      [{nmk:>3}]  {a} + {b} + {c} = {a+b+c}")
        print("  identity 2:  Phi_Q + eta_Q - lam p - mu q - f   coefficient-by-coefficient:")
        for k,nmk in (((0,0),"1"),((1,0),"p"),((0,1),"q"),((2,0),"p^2"),((1,1),"pq"),((0,2),"q^2")):
            a=PhiQ.get(k,F(0)); b=etaQ if k==(0,0) else -lam if k==(1,0) else -mu if k==(0,1) else F(0); c=-f_poly.get(k,F(0))
            print(f"      [{nmk:>3}]  {a} + {b} + {c} = {a+b+c}")
    return J,(etaP,etaQ,lam,mu)

# ---------- lower bound: affine-annihilating circuit (Section 51.2) ----------
def circuit_bound(f_poly,pts,w):
    assert sum(w)==0 and sum(a*x for (x,y),a in zip(pts,w))==0 and sum(a*y for (x,y),a in zip(pts,w))==0,"affine moments"
    assert all(x>=0 and y>=0 and x+y<=1 for x,y in pts),"point outside simplex"
    ev=lambda x,y: sum(c*x**i*y**j for (i,j),c in f_poly.items())
    s=sum(a*ev(x,y) for (x,y),a in zip(pts,w))
    return 2*abs(s)/sum(abs(a) for a in w), s
def polyquad(a,b,c): return cl({(2,0):F(a),(1,1):F(b),(0,2):F(c)})

def main():
    print("="*100+"\nNQE Section 51 closure check -- exact rational arithmetic\n"+"="*100)
    f0=polyquad(-1,-1,1)
    print("\n### A. Native certificate, target f0=(alpha,beta,gamma)=(-1,-1,1) (blocks from the archive's own Stage-3A.7 witness)")
    J0,m0=check_certificate("NATIVE (-1,-1,1)",f0,NATIVE_P,NATIVE_Q)
    assert J0==F(25,64)
    # base lower-bound circuit for (-1,1,1): Section 51.2, points/weights as printed there
    pts_a=[(F(0),F(1,2)),(F(3,8),F(0)),(F(3,8),F(5,8)),(F(1),F(0))]; w_a=[5,-4,-4,3]
    bound,s=circuit_bound(polyquad(-1,1,1),pts_a,[F(x) for x in w_a]); assert bound==F(25,64)
    print(f"\n### B. Circuit lower bound for (-1,1,1): weighted sum {s}, sum|w|=16, J >= {bound}")
    # ---------- orbit under 6 simplex automorphisms x sign ----------
    print("\n### C. Orbit: every (perm of (p,q,r), sign) applied to the native certificate and circuit")
    seen={}
    for pm in itertools.permutations(range(3)):
        Tp,Tq=COORD[pm[0]],COORD[pm[1]]
        for sgn in (1,-1):
            fT=sc(subs(f0,Tp,Tq),sgn); quad_part=tuple(fT.get(k,F(0)) for k in ((2,0),(1,1),(0,2)))
            tgt=polyquad(*quad_part)
            # transport the certificate: Phi o T has Gram blocks pullback(); sign -1 swaps the roles of P and Q
            bp,bq=pullback(NATIVE_P,Tp,Tq),pullback(NATIVE_Q,Tp,Tq)
            if sgn==-1: bp,bq=bq,bp
            # the identities hold for f_T = sgn*(f0 o T) EXACTLY (affine part included) -- use the full polynomial
            J,mult=check_certificate(f"T=perm{pm} sign={sgn:+d}  quad part (alpha,beta,gamma)={tuple(str(x) for x in quad_part)}",fT,bp,bq,verbose=False)
            assert J==F(25,64)
            seen.setdefault(quad_part,[]).append((pm,sgn,mult))
    # lower bound for every orbit member: permute the base circuit's points by the 6 barycentric permutations (exact)
    def permpts(pm,pts):
        out=[]
        for (x,y) in pts:
            c=[x,y,1-x-y]; out.append((c[pm[0]],c[pm[1]]))
        return out
    for qp in sorted(seen):
        pure=polyquad(*qp); best=None
        for pm in itertools.permutations(range(3)):
            b,_s=circuit_bound(pure,permpts(pm,pts_a),[F(x) for x in w_a]); best=b if best is None else max(best,b)
        assert best==F(25,64),("no 25/64 circuit found for",qp,best)
    print(f"  lower bound 25/64 re-established by an exact permuted circuit for every orbit member.")
    print(f"  {len(seen)} distinct targets (alpha,beta,gamma) reached; each verified with J=25/64, PSD blocks, identities exact.")
    for qp in sorted(seen): print("   target",tuple(str(x) for x in qp),"via",len(seen[qp]),"symmetry element(s)")
    # ---------- D. the two named targets in full detail ----------
    print("\n### D. The two named targets, full detail")
    for tgt,(pm,sgn) in (((-1,1,1),((1,0,2),-1)),((1,1,-1),((0,1,2),-1))):
        Tp,Tq=COORD[pm[0]],COORD[pm[1]]
        fT=sc(subs(f0,Tp,Tq),sgn); quad_part=tuple(fT.get(k,F(0)) for k in ((2,0),(1,1),(0,2)))
        assert quad_part==tuple(F(x) for x in tgt)
        bp,bq=pullback(NATIVE_P,Tp,Tq),pullback(NATIVE_Q,Tp,Tq)
        if sgn==-1: bp,bq=bq,bp
        print(f"\nTransformation for target {tgt}: T(p,q,r)=({['p','q','r'][pm[0]]},{['p','q','r'][pm[1]]},{['p','q','r'][pm[2]]}), sign={sgn:+d}  "
              f"=> f_native o T = {show(subs(f0,Tp,Tq))};  sign -1 swaps P/Q roles;  residual affine part of f_T: {show({k:v for k,v in fT.items() if sum(k)<2})}")
        J,mult=check_certificate(f"TARGET {tgt}",fT,bp,bq)
        # Section-51 identity uses the PURE form f=alpha p^2+beta pq+gamma q^2; re-derive multipliers for that exact f:
        pure=polyquad(*tgt)
        Jp,multp=check_certificate(f"TARGET {tgt} -- pure quadratic f (no affine remainder), multipliers re-solved",pure,bp,bq,verbose=False)
        print(f"  with the PURE form f={show(pure)}: multipliers (eta_P,eta_Q,lam,mu)={tuple(str(x) for x in multp)}, J={Jp}")
        assert Jp==F(25,64)
        pts=pts_a if tgt==(-1,1,1) else [(y,x) for x,y in pts_a]
        wts=[F(x) for x in w_a]
        bnd,s=circuit_bound(pure,pts,wts); assert bnd==F(25,64)
        print(f"  lower bound: circuit points {[(str(x),str(y)) for x,y in pts]}, weights {w_a}: weighted sum {s}, sum|w|=16 => J >= {bnd}")
        print(f"  RESULT for {tgt}: 25/64 <= inf J <= 25/64  =>  inf J = 25/64 (attained).")
    print("\nALL ASSERTIONS PASSED.  Scope: the two named targets and their symmetry orbit; canonical Section 51 specification only.")
    print("Not established: the full admissible (alpha,beta,gamma) problem, historical provenance (R0-R3), or any gate promotion.")
if __name__=="__main__":
    main()
    print("sha256(this script) =",hashlib.sha256(open(__file__,'rb').read()).hexdigest())
