#!/usr/bin/env python3
"""Exact independent checks for the declared NQE canonical ansatz.

Uses SymPy over exact integers/rationals. The copied v0.1 JSON files are comparison
snapshots, not historical primary evidence. This script never reads an RREF file.
Exit 0 means only that the declared canonical model matches the specified draft
snapshots and its internal checks; it does not pass historical R0/R2.
"""
from __future__ import annotations
import csv, hashlib, json, sys
from pathlib import Path
import sympy as sp

ROOT = Path(__file__).resolve().parent
REF = ROOT / 'reference_drafts'
OUT = ROOT / 'results'
OUT.mkdir(exist_ok=True)

MOMENTS = [
    ('y00',0,0),('y10',1,0),('y01',0,1),('y20',2,0),('y11',1,1),('y02',0,2),
    ('y30',3,0),('y21',2,1),('y12',1,2),('y03',0,3),('y40',4,0),('y31',3,1),('y22',2,2),('y13',1,3),('y04',0,4)
]
p,q=sp.symbols('p q')

def sha(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for chunk in iter(lambda:f.read(1<<20),b''): h.update(chunk)
    return h.hexdigest()

def upper_names(prefix,n):
    return [(f'{prefix}[{i+1},{j+1}]',i,j) for i in range(n) for j in range(i,n)]

def build_poly(prefix):
    v0=sp.Matrix([1,p,q,p**2,p*q,q**2])
    v=sp.Matrix([1,p,q])
    groups=[('S0',v0,sp.Integer(1)),('S1',v,p),('S2',v,q),('S3',v,1-p-q)]
    poly=sp.Integer(0)
    ordered=[]
    for name,vec,loc in groups:
        n=len(vec)
        for var,i,j in upper_names(name,n):
            x=sp.Symbol(f'{prefix}_{var.replace("[","_").replace("]","").replace(",","_")}')
            ordered.append((var,x))
            factor=1 if i==j else 2
            poly += loc*factor*x*vec[i]*vec[j]
    return sp.Poly(sp.expand(poly),p,q), ordered

def map_dict(poly, ordered):
    coeffs={name: sp.Integer(0) for name,_ in ordered}
    for name,sym in ordered:
        coeffs[name]=sp.expand(poly.as_expr()).coeff(sym)
    rows=[]
    for m,i,j in MOMENTS:
        mon=p**i*q**j
        rows.append([sp.expand(coeffs[name]).coeff(p,i).coeff(q,j) for name,_ in ordered])
    return rows

def main():
    checks=[]
    map_ref=json.load(open(REF/'NQE_R1_Gram_Polynomial_Coefficient_Map_v0.1_DRAFT.json',encoding='utf-8'))
    station_ref=json.load(open(REF/'NQE_R1_Stationarity_System_Structure_v0.1_DRAFT.json',encoding='utf-8'))
    spec=json.load(open(ROOT/'canonical_specification.json',encoding='utf-8'))

    # Independently expand the canonical polynomial for both measure labels.
    polyP, orderedP=build_poly('P')
    polyQ, orderedQ=build_poly('Q')
    expected_names=[x['name'] for x in map_ref['independent_gram_variable_order']]
    got_names=[name for name,_ in orderedP]
    if got_names != expected_names:
        raise AssertionError(f'Gram variable ordering differs: got {got_names[:3]} ... expected {expected_names[:3]}')
    derivedP=map_dict(polyP,orderedP)
    derivedQ=map_dict(polyQ,orderedQ)
    stored_rows=map_ref['moment_row_order']
    nmap=0
    for ri, (mom,_,_) in enumerate(MOMENTS):
        stored=stored_rows[ri]['coefficients']
        for ci,name in enumerate(expected_names):
            ref=sp.Rational(stored.get(name,'0'))
            if derivedP[ri][ci] != ref:
                raise AssertionError(f'P Gram mismatch {mom}/{name}: derived={derivedP[ri][ci]} stored={ref}')
            if derivedQ[ri][ci] != ref:
                raise AssertionError(f'Q Gram mismatch {mom}/{name}: derived={derivedQ[ri][ci]} stored={ref}')
            nmap += 2
    checks.append({'name':'gram_polynomial_map','status':'PASS','comparisons':nmap,'expected':1170,'residual_nonzero_count':0,
                   'scope':'independent symbolic expansion vs prior canonical map snapshot; not historical provenance'})

    # Construct variable order and 30x82 stationarity K from the independent map.
    vars_global=[]
    for measure in ('P','Q'):
        vars_global.extend([name.replace('[',f'_{measure}[',1) for name in expected_names])
        vars_global.append(f'eta_{measure}')
    vars_global += ['lambda','mu']
    if len(vars_global)!=82 or len(set(vars_global))!=82: raise AssertionError('global variable layout invalid')
    K=[[sp.Integer(0) for _ in range(82)] for __ in range(30)]
    rowlabels=[]
    for mr,measure in enumerate(('P','Q')):
        offset=0 if measure=='P' else 40
        mrows=derivedP if measure=='P' else derivedQ
        for ri,(moment,_,_) in enumerate(MOMENTS):
            row=mr*15+ri
            rowlabels.append(f'{measure}:{moment}')
            for ci,val in enumerate(mrows[ri]): K[row][offset+ci]=val
            if moment=='y00': K[row][offset+39]=1
            if moment=='y10': K[row][80]=1 if measure=='P' else -1
            if moment=='y01': K[row][81]=1 if measure=='P' else -1
    storedK=station_ref['matrix_K']
    stored_vars=[x['name'] for x in station_ref['variable_order']]
    # normalize draft variable names to the same displayed order; compare columns via its own order.
    if len(storedK)!=30 or any(len(r)!=82 for r in storedK): raise AssertionError('stored candidate matrix is not 30x82')
    if stored_vars != vars_global:
        raise AssertionError(f'candidate matrix variable order mismatch: stored={stored_vars[:3]}..., derived={vars_global[:3]}...')
    nK=0; mismatch=[]
    for i in range(30):
        for j in range(82):
            a=sp.Rational(K[i][j]); b=sp.Rational(storedK[i][j]); nK+=1
            if a!=b: mismatch.append({'row':i+1,'column':j+1,'derived':str(a),'snapshot':str(b)})
    if mismatch:
        (OUT/'stationarity_matrix_mismatches.json').write_text(json.dumps(mismatch,indent=2)+'\n')
        raise AssertionError(f'{len(mismatch)} candidate stationarity matrix mismatches; see results/stationarity_matrix_mismatches.json')
    checks.append({'name':'stationarity_matrix','status':'PASS','comparisons':nK,'expected':2460,'mismatch_count':0,
                   'scope':'independently derived canonical K vs prior candidate matrix snapshot; not historical R2'})

    # Derive objective gradients by symbolic differentiation, then compare all 30 RHS entries.
    kappa,A_H,B_H,C_H=sp.symbols('kappa A_H B_H C_H')
    yP=sp.symbols('yP_0:15'); yQ=sp.symbols('yQ_0:15')
    cH=sp.Matrix([0,0,0,A_H,B_H,C_H,0,0,0,0,0,0,0,0,0])
    J= kappa*((cH.T*sp.Matrix(yP))[0]-(cH.T*sp.Matrix(yQ))[0])
    gradP=[sp.diff(J,y) for y in yP]
    gradQ=[sp.diff(J,y) for y in yQ]
    rhs_expr=[-x for x in gradP]+[-x for x in gradQ]
    expected_rhs=[]
    for measure in ('P','Q'):
        sign=-1 if measure=='P' else 1
        for moment,_,_ in MOMENTS:
            if moment=='y20': expected_rhs.append(sign*kappa*A_H)
            elif moment=='y11': expected_rhs.append(sign*kappa*B_H)
            elif moment=='y02': expected_rhs.append(sign*kappa*C_H)
            else: expected_rhs.append(sp.Integer(0))
    if len(rhs_expr)!=30 or any(sp.expand(a-b)!=0 for a,b in zip(rhs_expr,expected_rhs)):
        raise AssertionError('symbolically differentiated objective RHS differs from canonical RHS vector')
    if sum(x!=0 for x in rhs_expr)!=6: raise AssertionError('RHS support mismatch')
    rhs=[str(x) for x in expected_rhs]
    if station_ref['rhs_symbols'] != [
        '0','0','0','-c_P_y20','-c_P_y11','-c_P_y02','0','0','0','0','0','0','0','0','0',
        '0','0','0','-c_Q_y20','-c_Q_y11','-c_Q_y02','0','0','0','0','0','0','0','0','0']:
        raise AssertionError('unexpected legacy RHS snapshot layout')
    checks.append({'name':'objective_rhs_signs','status':'PASS','rhs_entries_compared':30,'nonzero_symbolic_entries':6,
                   'P_rhs':['-kappa*A_H','-kappa*B_H','-kappa*C_H'],'Q_rhs':['+kappa*A_H','+kappa*B_H','+kappa*C_H'],
                   'scope':'conditional on declared common-vector objective and candidate Lagrangian; kappa remains symbolic'})

    # Identity normalization and invertible diagonal equivariance algebra.
    W=sp.eye(30)
    Kmat=sp.Matrix(K)
    if W*Kmat != Kmat: raise AssertionError('W=I does not preserve K')
    b=sp.Matrix([sp.Symbol('b_'+str(i)) for i in range(30)])
    if W*b != b: raise AssertionError('W=I does not preserve RHS')
    d=sp.diag(*[sp.Symbol(f'w{i}', nonzero=True) for i in range(30)])
    if any(sp.simplify((d*Kmat)[i,j]-d[i,i]*K[i][j])!=0 for i in range(30) for j in range(82)):
        raise AssertionError('diagonal left multiplication failed')
    checks.append({'name':'row_normalization','status':'PASS','W':'I_30','identity_equivariance':'PASS',
                   'invertible_diagonal_rule':'symbolically checked as left multiplication; invertibility required for same solution set'})

    # Verify dimensions and row ordering metadata.
    if spec['expected_audit_counts'] != {'gram_coefficient_comparisons':1170,'stationarity_matrix_entries':2460,'stationarity_rhs_entries':30,'historical_R2_mismatch_count':'UNKNOWN until authenticated historical K and aligned RHS are recovered'}:
        raise AssertionError('canonical specification audit counts drifted')
    # Persist exact canonical matrix and symbolic RHS as actual outputs.
    with (OUT/'K_canonical_exact.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.writer(f); w.writerow(vars_global)
        for row in K: w.writerow([str(x) for x in row])
    with (OUT/'rhs_canonical_symbolic.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.writer(f); w.writerow(['row','equation','rhs'])
        for i,(label,expr) in enumerate(zip(rowlabels,expected_rhs),start=1): w.writerow([i,label,str(expr)])
    for measure, rows in [('P',derivedP),('Q',derivedQ)]:
        with (OUT/f'gram_map_{measure}_exact.csv').open('w',newline='',encoding='utf-8') as f:
            w=csv.writer(f); w.writerow(['moment']+expected_names)
            for (moment,_,_), row in zip(MOMENTS,rows): w.writerow([moment]+[str(x) for x in row])

    report={
      'artifact':'NQE_R1_CANONICAL_RECONSTRUCTION_v1.0 exact verification report',
      'status':'CANONICAL_INTERNAL_CHECKS_PASS; HISTORICAL R0/R2 NOT PASSED',
      'arithmetic':'SymPy exact symbolic/integer arithmetic; no floating-point tolerance',
      'runtime':{'python':sys.version.split()[0],'sympy':sp.__version__},
      'rref_used_for_derivation':False,
      'checks':checks,
      'source_snapshot_hashes':{
        'gram_map_json':sha(REF/'NQE_R1_Gram_Polynomial_Coefficient_Map_v0.1_DRAFT.json'),
        'stationarity_json':sha(REF/'NQE_R1_Stationarity_System_Structure_v0.1_DRAFT.json'),
        'canonical_specification':sha(ROOT/'canonical_specification.json')
      },
      'limitations':[
        'Comparison fixtures are prior candidate draft snapshots, not authenticated historical sources.',
        'Objective scale kappa remains symbolic and historically unresolved.',
        'Multiplier signs are tested only under the declared candidate Lagrangian.',
        'No historical K_hist or aligned b_hist was available; R2 mismatch count remains UNKNOWN.',
        'No SDP solver or Track B feasibility result is invoked or claimed.'
      ],
      'governance':spec['governance']
    }
    (OUT/'canonical_verification_report.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    with (OUT/'canonical_verification_report.md').open('w',encoding='utf-8') as f:
        f.write('# NQE R1 Canonical Reconstruction v1.0: Verification Report\n\n')
        f.write('**Result: CANONICAL INTERNAL CHECKS PASS; HISTORICAL R0/R2 NOT PASSED.**\n\n')
        f.write('Executed with exact SymPy symbolic/integer arithmetic. No RREF input was used.\n\n')
        f.write('| Check | Result | Count / scope |\n|---|---|---|\n')
        for c in checks:
            f.write(f"| {c['name']} | {c['status']} | {c.get('comparisons',c.get('rhs_entries',c.get('W','-')))} |\n")
        f.write('\n## Limitations\n\n')
        for x in report['limitations']: f.write(f'- {x}\n')
        f.write('\n## Governance (unchanged)\n\n')
        for k,v in report['governance'].items(): f.write(f'- **{k}:** {v}\n')
    print(json.dumps({'status':report['status'],'checks':checks},indent=2))
    return 0

if __name__=='__main__':
    try: raise SystemExit(main())
    except Exception as e:
        print(f'VERIFICATION_FAILURE: {type(e).__name__}: {e}',file=sys.stderr)
        raise
