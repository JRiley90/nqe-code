"""(1) Maps vec.json (flat 82-vectors, variable order of stage3a7) into the Sec.14 checker's candidate-JSON schema, values unchanged.
(2) INDEPENDENT Fraction-based residual check of K_raw_canonical.txt * x = rhs(H*) -- this is NOT embed_test_reconstructed.py.
Usage: python3 -I build_candidates_and_canonical_check.py <vec.json> <K_raw_canonical.txt> <rhs_raw_canonical.txt> <outdir>"""
import sys,json,re,itertools,os
from fractions import Fraction as F
vec=json.load(open(sys.argv[1])); outdir=sys.argv[4]; os.makedirs(outdir,exist_ok=True)
SPECS=[('S0P',6,0),('S1P',3,21),('S2P',3,27),('S3P',3,33),('S0Q',6,40),('S1Q',3,61),('S2Q',3,67),('S3Q',3,73)]
def block(x,n,s):
    M=[[None]*n for _ in range(n)];q=s
    for i in range(n):
        for j in range(i,n): M[i][j]=M[j][i]=x[q];q+=1
    return M
def parse_matrix(path):
    t=open(path).read().strip(); m=re.fullmatch(r"Matrix\(\[(.*)\]\)",t,re.S); body=m.group(1)
    rows=re.findall(r"\[([^\[\]]*)\]",body); return [[c.strip() for c in r.split(",")] for r in rows]
K=[[F(c) for c in r] for r in parse_matrix(sys.argv[2])]
R=parse_matrix(sys.argv[3]); assert len(K)==30 and all(len(r)==82 for r in K) and len(R)==30 and all(len(r)==1 for r in R)
H={"A":F(-1),"B":F(-1),"C":F(1)}
def rv(s):
    m=re.fullmatch(r"([+-]?)([ABC])_H",s)
    if m: return (-1 if m.group(1)=='-' else 1)*H[m.group(2)]
    return F(s)
rhs=[rv(r[0]) for r in R]
for name in ("Certificate_I_x_82","Certificate_II_x_82"):
    x=vec[name]; assert len(x)==82
    xs=[F(v) for v in x]
    cand={"H":{"A":"-1","B":"-1","C":"1"},"eta_P":x[39],"eta_Q":x[79],"lambda":x[80],"mu":x[81],
          "blocks":{nm:block(x,n,s) for nm,n,s in SPECS}}
    fn=os.path.join(outdir,"trackb_candidate_"+name.replace("_x_82","")+".json"); json.dump(cand,open(fn,"w"),indent=1)
    # re-flatten exactly as the checker does (per-measure order, upper triangle row-major, eta after S3, then lambda, mu)
    flat=[]
    for meas in "PQ":
        for b in ("S0","S1","S2","S3"):
            M=cand["blocks"][b+meas]; flat+= [M[i][j] for i in range(len(M)) for j in range(i,len(M))]
        flat.append(cand["eta_"+meas])
    flat+=[cand["lambda"],cand["mu"]]
    print(name,"candidate JSON written:",fn,"| re-flatten equals supplied vector:",flat==x)
    res=[sum(K[i][k]*xs[k] for k in range(82))-rhs[i] for i in range(30)]
    print("  canonical K*x - rhs(H*): nonzero rows =",[i for i,v in enumerate(res) if v!=0],"| zero rows =",sum(v==0 for v in res),"of 30")
