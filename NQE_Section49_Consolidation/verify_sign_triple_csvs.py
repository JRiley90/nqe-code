#!/usr/bin/env python3
"""Standalone exact-rational verifier for the included sign-triple CSVs.
Does not import the witness constructor. Canonical Track B-C only."""
import csv,itertools,json,hashlib
from pathlib import Path
import sympy as sp
HERE=Path(__file__).resolve().parent
KPATH=HERE/'K_canonical_exact.csv'
with KPATH.open(newline='') as f: rows=list(csv.reader(f))
header=rows[0]; K=sp.Matrix([[sp.Rational(v) for v in row] for row in rows[1:]])
assert K.shape==(30,82)
targets={
'witness_1_1_m1.csv':(1,1,-1),
'witness_m1_m1_1.csv':(-1,-1,1),
'witness_1_m1_1.csv':(1,-1,1),
'witness_m1_1_m1.csv':(-1,1,-1),
}
results=[]
for filename,coeff in targets.items():
 with (HERE/filename).open(newline='') as f: rows=list(csv.DictReader(f))
 vals={r['variable']:sp.Rational(r['exact_value']) for r in rows}
 assert len(vals)==82 and set(vals)==set(header),filename
 x=sp.Matrix([vals[n] for n in header]); a,b,g=map(sp.Rational,coeff)
 rhs=sp.zeros(30,1); rhs[3],rhs[4],rhs[5]=-a,-b,-g; rhs[18],rhs[19],rhs[20]=a,b,g
 residual=K*x-rhs; assert all(v==0 for v in residual),filename
 blocks={}
 for i in range(4):
  for measure in ('P','Q'):
   name=f'S{i}_{measure}'; n=6 if i==0 else 3; M=sp.zeros(n,n)
   for var,val in vals.items():
    if var.startswith(name+'['):
     ii,jj=map(int,var[len(name)+1:-1].split(',')); M[ii-1,jj-1]=val; M[jj-1,ii-1]=val
   assert M==M.T
   blocks[name]=M
 total=0; negative=0
 for name,M in blocks.items():
  for size in range(1,M.rows+1):
   for inds in itertools.combinations(range(M.rows),size):
    det=sp.factor(M.extract(inds,inds).det()); total+=1; negative+=int(bool(det<0))
 assert total==168 and negative==0
 obj=sp.factor(-vals['eta_P']-vals['eta_Q'])
 L=max(abs(a)/4,abs(g)/4,abs(a-b+g)/4,abs(b)/8); U=(abs(a)+abs(b)+abs(g))/4
 assert obj==U
 results.append({'file':filename,'coefficients':list(map(str,coeff)),'csv_sha256':hashlib.sha256((HERE/filename).read_bytes()).hexdigest(),'stationarity_zero_rows':30,'principal_minors_checked':total,'negative_principal_minors':negative,'objective':str(obj),'lower_bound':str(L),'upper_bound':str(U),'gap':str(U-L),'bound_status':'OPTIMUM_CLOSED' if L==U else 'BRACKET_OPEN'})
out={'result':'PASS','scope':'NQE_R1_CANONICAL_RECONSTRUCTION_v1.0 / Track B-C only','source_K_sha256':hashlib.sha256(KPATH.read_bytes()).hexdigest(),'independent_of_constructor':True,'results':results,'limitations':['Polynomial coefficient-map reconstruction is not performed by this checker.','No historical K/RHS provenance or Track B-H gate promotion is established.']}
(HERE/'independent_sign_triple_csv_verification.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
