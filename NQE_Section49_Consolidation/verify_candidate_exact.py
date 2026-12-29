#!/usr/bin/env python3
"""Independent exact-rational verifier for candidate_minus1_1_1_exact.csv.
Reads the source K column order and candidate variable/value pairs. It does not import
or call the witness constructor.
"""
import csv, itertools, json, hashlib
from pathlib import Path
import sympy as sp
HERE=Path(__file__).resolve().parent
KPATH=HERE/'K_canonical_exact.csv'
CPATH=HERE/'candidate_minus1_1_1_exact.csv'
with open(KPATH,newline='') as f: rows=list(csv.reader(f))
header=rows[0]; K=sp.Matrix([[sp.Rational(v) for v in row] for row in rows[1:]])
assert K.shape==(30,82), K.shape
with open(CPATH,newline='') as f: crows=list(csv.DictReader(f))
values={r['variable']:sp.Rational(r['exact_value']) for r in crows}
assert len(values)==82 and set(values)==set(header), 'candidate variable set/order mismatch'
x=sp.Matrix([values[n] for n in header])
a,b,g=map(sp.Rational,(-1,1,1))
rhs=sp.zeros(30,1); rhs[3]=-a;rhs[4]=-b;rhs[5]=-g;rhs[18]=a;rhs[19]=b;rhs[20]=g
res=K*x-rhs
assert all(v==0 for v in res), [str(v) for v in res if v!=0]
# Rebuild each symmetric Gram block directly from CSV variable names.
blocks={}
for name,n in [(f'S{i}_{m}',6 if i==0 else 3) for m in ('P','Q') for i in range(4)]:
    M=sp.zeros(n,n)
    for var,val in values.items():
        if var.startswith(name+'['):
            ij=var[len(name)+1:-1].split(','); i,j=map(int,ij); M[i-1,j-1]=val; M[j-1,i-1]=val
    blocks[name]=M
minor_total=0; negatives=[]; block_report={}
for name,M in blocks.items():
    assert M==M.T, f'{name} not symmetric'
    minors=[]
    for r in range(1,M.rows+1):
        for inds in itertools.combinations(range(M.rows),r):
            d=sp.factor(M.extract(inds,inds).det()); minors.append(d); minor_total+=1
            if d<0: negatives.append((name,tuple(i+1 for i in inds),str(d)))
    block_report[name]={'dimension':M.rows,'symmetric':True,'principal_minors_checked':len(minors),'minimum_principal_minor':str(min(minors))}
assert minor_total==168 and not negatives, (minor_total,negatives)
mults={k:values[k] for k in ('eta_P','eta_Q','lambda','mu')}
obj=sp.factor(-mults['eta_P']-mults['eta_Q'])
assert obj==sp.Rational(3,4), obj
out={'result':'PASS_WITHIN_CANONICAL_SPECIFICATION_ONLY','verifier':'standalone; no constructor import','coefficients':['-1','1','1'],'matrix_shape':[30,82], 'variables':len(values),'variable_set_matches_K_header':True,'stationarity_rows':30,'exact_zero_residual_rows':sum(v==0 for v in res),'all_residuals_zero':all(v==0 for v in res),'gram_blocks':block_report,'principal_minors_checked':minor_total,'negative_principal_minors':len(negatives),'multipliers':{k:str(v) for k,v in mults.items()},'objective':'3/4','K_sha256':hashlib.sha256(KPATH.read_bytes()).hexdigest(),'candidate_sha256':hashlib.sha256(CPATH.read_bytes()).hexdigest(),'scope':'Declared canonical Track B-C only; not historical Track B-H; this candidate is a newly constructed replacement, not the unavailable previously reported witness.'}
(HERE/'independent_verification.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
