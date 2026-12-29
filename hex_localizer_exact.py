"""Order-2 localizer certificate for T+ = L+ - f (f=p^2-q^2) over Q(sqrt2):  T+ = v^T G0 v + p v^T G1 v + q v^T G2 v + (1-p-q) v^T G3 v,  v=(1,p,q).
Step 1: exact linear algebra (coefficient matching + vanishing at contact points). Step 2: float search of the affine family for a PSD point,
rationalise, Step 3: exact verification (identity + principal minors) in Q(sqrt2)."""
import sys,os,itertools,numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
from q2 import Q2,S2
r=S2-1
# polynomials as dict {(i,j):coef} for p^i q^j
def padd(a,b,s=1):
    c=dict(a)
    for k,v in b.items(): c[k]=c.get(k,Q2(0))+s*v
    return c
def pmul(a,b):
    c={}
    for (i,j),x in a.items():
        for (k,l),y in b.items(): c[(i+k,j+l)]=c.get((i+k,j+l),Q2(0))+x*y
    return c
one={(0,0):Q2(1)}; P={(1,0):Q2(1)}; Qm={(0,1):Q2(1)}; Rm=padd(padd(one,P,-1),Qm,-1)
v=[one,P,Qm]
Tp={(0,0):r*r,(1,0):2*r,(0,1):-2*r,(2,0):Q2(-1),(0,2):Q2(1)}
mults=[one,P,Qm,Rm]
idx=[(i,j) for i in range(3) for j in range(i,3)]   # 6 entries per block
mons=sorted({(i,j) for i in range(4) for j in range(4) if i+j<=3})
nvar=24
cols=[]  # column k -> poly contributed by unit entry k
for b in range(4):
    for (i,j) in idx:
        base=pmul(v[i],v[j]); 
        if i!=j: base={k:2*c for k,c in base.items()}
        cols.append(pmul(mults[b],base))
rows=[];rhs=[]
for m in mons:
    rows.append([c.get(m,Q2(0)) for c in cols]); rhs.append(Tp.get(m,Q2(0)))
def ent(b,i,j):
    i,j=min(i,j),max(i,j); return b*6+idx.index((i,j))
pts={"P1":[Q2(1),Q2(1),Q2(0)],"P2":[Q2(1),Q2(0),r]}
for b,pt in [(0,"P1"),(0,"P2"),(1,"P1"),(2,"P2"),(3,"P2")]:
    for i in range(3):
        row=[Q2(0)]*nvar
        for j in range(3): row[ent(b,i,j)]=row[ent(b,i,j)]+pts[pt][j]
        rows.append(row); rhs.append(Q2(0))
# Gauss-Jordan over Q(sqrt2)
A=[rw[:]+[rh] for rw,rh in zip(rows,rhs)]; piv=[]; rk=0
for c in range(nvar):
    pr=next((i for i in range(rk,len(A)) if A[i][c]!=Q2(0)),None)
    if pr is None: continue
    A[rk],A[pr]=A[pr],A[rk]; iv=A[rk][c].inv(); A[rk]=[x*iv for x in A[rk]]
    for i in range(len(A)):
        if i!=rk and A[i][c]!=Q2(0):
            f=A[i][c]; A[i]=[x-f*y for x,y in zip(A[i],A[rk])]
    piv.append(c); rk+=1
incons=[i for i in range(rk,len(A)) if A[i][nvar]!=Q2(0)]
free=[c for c in range(nvar) if c not in piv]
print("rank",rk,"| inconsistent rows:",len(incons),"| free parameters:",len(free))
def solve(par):   # par: dict free col -> Q2/Fraction
    x=[Q2(0)]*nvar
    for c,vv in par.items(): x[c]=Q2._c(vv)
    for k,c in enumerate(piv): x[c]=A[k][nvar]-sum((A[k][f]*x[f] for f in free),Q2(0))
    return x
def blocks(x): 
    out=[]
    for b in range(4):
        M=[[None]*3 for _ in range(3)]
        for i in range(3):
            for j in range(3): M[i][j]=x[ent(b,i,j)]
        out.append(M)
    return out
def eigmin(x):
    m=[]
    for M in blocks(x):
        Mf=np.array([[float(e) for e in row] for row in M]); m.append(np.linalg.eigvalsh(Mf)[0])
    return m
from scipy.optimize import minimize
def viol(z):
    x=solve(dict(zip(free,[F(float(t)).limit_denominator(10**6) for t in z]))); return -sum(min(0,e) for e in eigmin(x))
rng=np.random.default_rng(0); best=None
for _ in range(60):
    z0=rng.normal(0,1,len(free)); res=minimize(viol,z0,method='Nelder-Mead',options={'xatol':1e-9,'fatol':1e-12,'maxiter':4000})
    if best is None or res.fun<best.fun: best=res
    if best.fun<1e-12: break
print("float search: min total PSD violation =",best.fun)
np.save("hex_loc_params.npy",best.x); print("free columns:",free); print("params:",best.x)

# ---- Step 2/3: rationalise and verify exactly ----
def minors_ok(M):
    for k in (1,2,3):
        for I in itertools.combinations(range(3),k):
            sub=[[M[i][j] for j in I] for i in I]
            d=sub[0][0] if k==1 else (sub[0][0]*sub[1][1]-sub[0][1]*sub[1][0] if k==2 else
              sub[0][0]*(sub[1][1]*sub[2][2]-sub[1][2]*sub[2][1])-sub[0][1]*(sub[1][0]*sub[2][2]-sub[1][2]*sub[2][0])+sub[0][2]*(sub[1][0]*sub[2][1]-sub[1][1]*sub[2][0]))
            if d<0: return False
    return True
found=None
for den in (4,8,16,32,64,128,256,1000):
    cand=[F(round(t*den),den) for t in best.x]
    for dz in itertools.product((-1,0,1),repeat=3):
        z=[c+F(d_,den) for c,d_ in zip(cand,dz)]
        x=solve(dict(zip(free,z)))
        if all(minors_ok(M) for M in blocks(x)): found=(z,x); break
    if found: break
print("exact PSD point found:",bool(found))
if found:
    z,x=found; print("free parameters (rational):",[str(t) for t in z])
    names=["sigma0","sigma1(p)","sigma2(q)","sigma3(1-p-q)"]
    for nm,M in zip(names,blocks(x)): print(nm,[[str(e) for e in row] for row in M])
    # exact polynomial identity check on a rational grid (degree<=3 in 2 vars)
    bad=0
    for i in range(-5,6):
        for j in range(-5,6):
            p,q=F(i,4),F(j,4); vv=[Q2(1),Q2(p),Q2(q)]; rr=1-p-q
            qd=lambda M:sum((M[a][b]*vv[a]*vv[b] for a in range(3) for b in range(3)),Q2(0))
            Bs=blocks(x); rhsv=qd(Bs[0])+p*qd(Bs[1])+q*qd(Bs[2])+rr*qd(Bs[3])
            Tv=r*r+2*r*(p-q)-p*p+q*q
            bad+= rhsv!=Tv
    print("identity violations on 11x11 rational grid (degree<=3 => conclusive for 11 pts/axis):",bad)
    print("all blocks PSD (all principal minors >= 0, exact in Q(sqrt2)):",all(minors_ok(M) for M in blocks(x)))
