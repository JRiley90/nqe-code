import re, sys, itertools
from fractions import Fraction as F
t=open(sys.argv[1]).read()
piv=[int(z) for z in re.search(r"Pivot columns \(0-based\): ([0-9, ]+)",t).group(1).split(",")]
free=[int(z) for z in re.search(r"Free columns \(0-based\): ([0-9, ]+)",t).group(1).split(",")]
rows=re.findall(r"^row (\d+): (.+)$",t,re.M)
A,B,C=F(-1),F(-1),F(1)   # H* parameters per the master (Appendix A header)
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
h=F(1,2)
cert={6:1,7:0,11:F(3,4),12:0,13:0,18:0,21:2,22:-h,23:0,24:1,25:1,26:F(5,4),27:8,28:0,29:-1,30:0,31:0,32:F(1,4),
 33:0,34:0,35:0,36:1,37:h,38:F(1,4),39:-30,46:1,47:0,51:F(3,4),52:0,53:0,58:0,
 61:10,62:-F(3,2),63:-1,64:1,65:1,66:F(5,4),67:0,68:0,69:0,70:0,71:0,72:F(1,4),73:0,74:0,75:0,76:1,77:h,78:F(1,4),79:-30,80:0,81:0}
missing=[j for j in free if j not in cert]; print("free cols not set by certificate:",missing)
x=[None]*82
for j,v in cert.items(): x[j]=F(v)
for i,(c,rhs) in enumerate(R):
    p=piv[i]; x[p]=rhs-sum(v*x[k] for k,v in c.items() if k!=p)
Z20=[3,5,8,10,12,14,15,16,17,20,43,45,48,50,52,54,55,56,57,60]; CAS=[18,58,4,9,13,44,49,53]
print("nonzero among Z20+cascade:",[(i,str(x[i])) for i in Z20+CAS if x[i]!=0])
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
for nm,M in blocks:
    n=len(M);bad=[]
    for r in range(1,n+1):
        for I in itertools.combinations(range(n),r):
            tot+=1;d=det([[M[i][j] for j in I] for i in I])
            if d<0: bad.append(([i+1 for i in I],str(d)))
    print(nm,"PSD" if not bad else "NOT PSD",bad[:4])
    if bad: neg.append(nm)
print("principal minors checked:",tot,"| blocks failing:",neg)
print("eta_P + eta_Q =",x[39]+x[79]," -> dual bound -(eta_P+eta_Q) =",-(x[39]+x[79]),"  (master claims 25/64 =",F(25,64),")")
for nm,M in blocks[:1]+blocks[4:5]: print(nm,[[str(v) for v in r] for r in M])
