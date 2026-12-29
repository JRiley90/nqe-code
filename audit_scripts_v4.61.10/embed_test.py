import re, sys, itertools
from fractions import Fraction as F
import numpy as np
t=open(sys.argv[1]).read()
rows=re.findall(r"^row (\d+): (.+)$",t,re.M)
A,B,C=-1,-1,1
def rhsval(s):
    s=s.strip(); m=re.fullmatch(r"([+-]?)(?:(\d+(?:/\d+)?)\*?)?([ABC])(?:/(\d+))?",s)
    if m:
        c=F(m.group(2)) if m.group(2) else F(1)
        if m.group(1)=='-': c=-c
        if m.group(4): c/=int(m.group(4))
        return c*{'A':A,'B':B,'C':C}[m.group(3)]
    return F(s)
R=[]
for _,r in rows:
    coef={};rhs=F(0)
    for part in r.split("|"):
        ix,val=part.strip().split(":");ix=int(ix)
        if ix==82: rhs=rhsval(val)
        else: coef[ix]=F(val)
    R.append((coef,rhs))
def sq(v,s=1):  # 3x3 sym entries upper-tri row-major of s*v v^T
    return [s*v[i]*v[j] for i in range(3) for j in range(i,3)]
h=F
def build(sgnQ=1):
    x=[F(0)]*82
    def put(start,vals):
        for k,v in enumerate(vals): x[start+k]=F(v)
    # P side
    put(0,[0]*21)
    s0=sq([F(1,2),-1,F(-1,2)]); 
    x[0],x[1],x[2],x[6],x[7],x[11]=s0[0],s0[1],s0[2],s0[3],s0[4],s0[5]
    put(21,sq([0,0,1],F(5,4))); put(27,sq([1,0,-1],F(5,4))); put(33,sq([0,0,1],F(5,4)))
    # Q side
    q0=sq([F(-3,8),0,1],F(9,10)); x[40],x[41],x[42],x[46],x[47],x[51]=q0
    put(61,sq([F(29,24),F(-4,3),-1],F(9,10))); put(67,sq([F(-3,8),0,1],F(1,10))); put(73,sq([F(-3,8),4,1],F(1,10)))
    return x
x=build()
# unknowns: etaP(39), etaQ(79), lam(80), mu(81). Each RREF row: sum coef*x = rhs
import numpy.linalg as la
M=[];b=[]
for coef,rhs in R:
    row=[float(coef.get(k,0)) for k in (39,79,80,81)]
    const=sum(v*x[k] for k,v in coef.items() if k not in (39,79,80,81))
    M.append(row); b.append(float(rhs-const))
M=np.array(M); b=np.array(b)
sol,res,rk,_=la.lstsq(M,b,rcond=None)
print("lstsq sol (etaP,etaQ,lam,mu):",sol,"max resid",np.max(abs(M@sol-b)),"rank",rk)
print("rows violated:",[i for i in range(30) if abs(M[i]@sol-b[i])>1e-9])

# ---- exact verification ----
x[39],x[79],x[80],x[81]=F(-1,4),F(-9,64),F(1),F(-3,4)
bad=[i for i,(coef,rhs) in enumerate(R) if sum(v*x[k] for k,v in coef.items())!=rhs]
print("EXACT: RREF rows violated:",bad,"of",len(R))
Z20=[3,5,8,10,12,14,15,16,17,20,43,45,48,50,52,54,55,56,57,60]; CAS=[18,58,4,9,13,44,49,53]
print("EXACT: nonzero in Z20+cascade:",[i for i in Z20+CAS if x[i]!=0])
def sym(start,n):
    M=[[F(0)]*n for _ in range(n)];q=start
    for i in range(n):
        for j in range(i,n): M[i][j]=M[j][i]=x[q];q+=1
    return M
def det(M):
    n=len(M);M=[r[:] for r in M];d=F(1)
    for c in range(n):
        p=next((r for r in range(c,n) if M[r][c]!=0),None)
        if p is None: return F(0)
        if p!=c: M[c],M[p]=M[p],M[c];d=-d
        d*=M[c][c]
        for r in range(c+1,n):
            f=M[r][c]/M[c][c];M[r]=[a-f*b for a,b in zip(M[r],M[c])]
    return d
blocks=[("S0P",sym(0,6)),("S1P",sym(21,3)),("S2P",sym(27,3)),("S3P",sym(33,3)),("S0Q",sym(40,6)),("S1Q",sym(61,3)),("S2Q",sym(67,3)),("S3Q",sym(73,3))]
tot=0;neg=[]
for nm,Mx in blocks:
    n=len(Mx)
    for r in range(1,n+1):
        for I in itertools.combinations(range(n),r):
            tot+=1
            if det([[Mx[i][j] for j in I] for i in I])<0: neg.append(nm)
print("EXACT: principal minors checked:",tot,"negative:",neg)
print("EXACT: etaP+etaQ =",x[39]+x[79]," objective -(etaP+etaQ) =",-(x[39]+x[79])," 25/64 =",F(25,64))
