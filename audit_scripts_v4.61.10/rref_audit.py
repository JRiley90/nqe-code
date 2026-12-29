import re, sys, itertools
from fractions import Fraction as F
path=sys.argv[1]
t=open(path).read()
piv=[int(z) for z in re.search(r"Pivot columns \(0-based\): ([0-9, ]+)",t).group(1).split(",")]
free=[int(z) for z in re.search(r"Free columns \(0-based\): ([0-9, ]+)",t).group(1).split(",")]
rows=re.findall(r"^row (\d+): (.+)$",t,re.M)
assert len(rows)==30 and len(piv)==30 and len(free)==52 and sorted(piv+free)==list(range(82))
def parse_rhs(s):
    s=s.strip(); m=re.fullmatch(r"([+-]?)(?:(\d+(?:/\d+)?)\*?)?([ABC])(?:/(\d+))?",s)
    if m:
        c=F(m.group(2)) if m.group(2) else F(1)
        if m.group(1)=='-': c=-c
        if m.group(4): c/=int(m.group(4))
        return {m.group(3):c}
    return {'1':F(s)}
# unknown vector columns: k_j (free) , params A,B,C ; affine expr = dict
R=[]; 
for _,r in rows:
    coef={}; rhs={}
    for part in r.split("|"):
        ix,val=part.strip().split(":"); ix=int(ix)
        if ix==82: rhs=parse_rhs(val)
        else: coef[ix]=F(val)
    R.append((coef,rhs))
# check RREF: pivot col coefficient 1 in own row, 0 in others; pivots increasing
ok=True
for i,(c,_) in enumerate(R):
    p=piv[i]
    if c.get(p)!=1: ok=False
    for j,(c2,_) in enumerate(R):
        if j!=i and c2.get(p,0)!=0: ok=False
    if any(k in piv and k!=p for k in c): ok=False
print("RREF form valid (unit pivots, zero elsewhere in pivot cols):",ok)
# x = affine in (k_free, A,B,C)
syms=['k%d'%j for j in free]+['A','B','C']
x={}
for j in free: x[j]={'k%d'%j:F(1)}
for i,(c,rhs) in enumerate(R):
    e={}
    for s,v in rhs.items():
        if s!='1': e[s]=e.get(s,0)+v
        elif v!=0: e['1']=v
    for k,v in c.items():
        if k==piv[i]: continue
        for s,w in x[k].items(): e[s]=e.get(s,0)-v*w
    x[piv[i]]=e
Z20=[3,5,8,10,12,14,15,16,17,20,43,45,48,50,52,54,55,56,57,60]
CAS=[18,58,4,9,13,44,49,53]
def rank_aug(idx):
    kc=['k%d'%j for j in free]; pc=['A','B','C','1']
    M=[[x[i].get(s,F(0)) for s in kc] for i in idx]
    Mp=[[x[i].get(s,F(0)) for s in kc+pc] for i in idx]
    def rank(M):
        M=[r[:] for r in M]; rk=0; ncol=len(M[0])
        for c in range(ncol):
            pr=next((r for r in range(rk,len(M)) if M[r][c]!=0),None)
            if pr is None: continue
            M[rk],M[pr]=M[pr],M[rk]
            M[rk]=[v/M[rk][c] for v in M[rk]]
            for r in range(len(M)):
                if r!=rk and M[r][c]!=0:
                    f=M[r][c]; M[r]=[a-f*b for a,b in zip(M[r],M[rk])]
            rk+=1
        return rk
    return rank(M),rank(Mp)
for name,idx in [("Z20",Z20),("Z20+cascade",Z20+CAS)]:
    rk,rka=rank_aug(idx)
    print(name,"eqs",len(idx),"rank(k-part)",rk,"rank incl A,B,C,const cols",rka,"affine dim",52-rk,
          "| consistent for ALL A,B,C:",rk==rka)
# note: with A,B,C,const columns included, rank>rk means constraints impose conditions on A,B,C (or const)
# Also: rank of K itself = 30 (pivot structure) ; check no zero-rhs inconsistency
print("hom. part rank of Z20 over free k only:",rank_aug(Z20)[0])
