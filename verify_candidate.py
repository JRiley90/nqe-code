import csv,json,hashlib,itertools
from fractions import Fraction as F
from pathlib import Path
from sympy import Matrix, Rational
base=Path(__file__).resolve().parent
Kp=base/'K_canonical_exact.csv'; jp=base/'candidate_J_1_3_exact.json'; cp=base/'candidate_J_1_3_exact.csv'
raw=Kp.read_bytes(); h=hashlib.sha256(raw).hexdigest()
J=json.loads(jp.read_text())
assert h==J['source_K_sha256'], (h,J['source_K_sha256'])
with Kp.open(newline='') as f: rows=list(csv.reader(f))
headers=rows[0]; K=Matrix([[Rational(v) for v in row] for row in rows[1:]])
assert K.shape==(30,82)
with cp.open(newline='') as f: vv=list(csv.DictReader(f))
assert len(vv)==82
xmap={r['variable']:Rational(r['exact_value']) for r in vv}
assert len(xmap)==82 and set(headers)==set(xmap)
x=Matrix([xmap[k] for k in headers])
rhs=Matrix.zeros(30,1)
a=b=g=Rational(1)
for i,val in [(3,-a),(4,-b),(5,-g),(18,a),(19,b),(20,g)]: rhs[i]=val
res=K*x-rhs
assert all(v==0 for v in res), [i for i,v in enumerate(res) if v!=0]
blocks={k:Matrix([[Rational(v) for v in row] for row in arr]) for k,arr in J['gram_blocks'].items()}
assert len(blocks)==8
minor_count=0; neg=[]; min_by={}
for name,M in blocks.items():
    assert M==M.T
    min_by[name]=None
    for size in range(1,M.rows+1):
      for inds in itertools.combinations(range(M.rows),size):
        d=M.extract(inds,inds).det(method='domain-ge')
        minor_count+=1
        if d<0: neg.append((name,inds,str(d)))
        if min_by[name] is None or d<min_by[name]: min_by[name]=d
assert minor_count==168 and not neg
assert -xmap['eta_P']-xmap['eta_Q']==Rational(1,3)
print(json.dumps({'source_K_sha256':h,'K_shape':list(K.shape),'candidate_variables':len(xmap),'stationarity_zero_rows':len(res),'principal_minors_checked':minor_count,'negative_principal_minors':len(neg),'minimum_principal_minor_by_block':{k:str(v) for k,v in min_by.items()},'objective':str(-xmap['eta_P']-xmap['eta_Q']),'status':'PASS'},indent=2))
