"""Exact check of externally supplied 82-element rational vectors against stage3a7 RREF, Z20+cascade zeros, 168 minors, objective.
Usage: python3 -I check_arrays.py <vec.json> <stage3a7_rational_reduction.txt> <embed_test.py (for reference vectors)>"""
import sys,json,re,itertools
from fractions import Fraction as F
J=json.load(open(sys.argv[1])); t=open(sys.argv[2]).read()
rows=re.findall(r"^row (\d+): (.+)$",t,re.M)
A,B,C=[F(J["H"][k]) for k in "ABC"]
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
Z20=[3,5,8,10,12,14,15,16,17,20,43,45,48,50,52,54,55,56,57,60]; CAS=[18,58,4,9,13,44,49,53]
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
for name in ("Certificate_I_x_82","Certificate_II_x_82"):
    raw=J[name]; print(name,"length",len(raw))
    x=[F(v) for v in raw]
    bad=[i for i,(c,r) in enumerate(R) if sum(v*x[k] for k,v in c.items())!=r]
    print(" RREF rows violated:",bad)
    print(" nonzero Z20+cascade:",[i for i in Z20+CAS if x[i]!=0])
    def sym(s,n):
        M=[[F(0)]*n for _ in range(n)];q=s
        for i in range(n):
            for j in range(i,n): M[i][j]=M[j][i]=x[q];q+=1
        return M
    tot=0;neg=[]
    for nm,M in [("S0P",sym(0,6)),("S1P",sym(21,3)),("S2P",sym(27,3)),("S3P",sym(33,3)),("S0Q",sym(40,6)),("S1Q",sym(61,3)),("S2Q",sym(67,3)),("S3Q",sym(73,3))]:
        n=len(M)
        for r in range(1,n+1):
            for I in itertools.combinations(range(n),r):
                tot+=1
                if det([[M[i][j] for j in I] for i in I])<0: neg.append(nm)
    print(" minors:",tot,"negative:",neg)
    print(" objective -(etaP+etaQ) =",-(x[39]+x[79])," claimed",J["claimed_objective"])
