#!/usr/bin/env python3
"""Exact rational feasible-point construction for canonical NQE stationarity + PSD.

This is Track B-C only. It uses the declared canonical K and RHS convention,
not historical K/RHS. It constructs a feasible point for a rational test vector
(alpha,beta,gamma) = kappa*(A_H,B_H,C_H) by summing three explicit rank-one
Gram certificates, swapping P/Q for negative coefficients.
"""
from __future__ import annotations
import csv, itertools, json, hashlib
from pathlib import Path
import sympy as sp

ROOT = Path(__file__).resolve().parents[1] / 'NQE_R1_CANONICAL_RECONSTRUCTION_v1.0'
OUT = Path(__file__).resolve().parent
K_PATH = ROOT / 'results' / 'K_canonical_exact.csv'
RHS_PATH = ROOT / 'results' / 'rhs_canonical_symbolic.csv'

# Exact rational test fixture; these are diagnostics, not historical coefficients.
ALPHA, BETA, GAMMA = sp.Rational(2), sp.Rational(-3), sp.Rational(5)

ZERO6 = sp.zeros(6, 6)
ZERO3 = sp.zeros(3, 3)

def outer(v):
    v = sp.Matrix(v)
    return v * v.T

def blank_blocks():
    return {f'S{i}_{m}': sp.zeros(6 if i == 0 else 3, 6 if i == 0 else 3)
            for m in ('P','Q') for i in range(4)}

def cert_p2():
    b = blank_blocks()
    b['S1_P'] = outer([-1,1,0])
    b['S2_P'] = outer([0,1,0])
    b['S3_P'] = outer([0,1,0])
    b['S0_Q'] = outer([-sp.Rational(1,2),1,0,0,0,0])
    return b, {'eta_P':sp.Integer(0), 'eta_Q':-sp.Rational(1,4), 'lambda':sp.Integer(-1), 'mu':sp.Integer(0)}

def cert_pq():
    b = blank_blocks()
    b['S1_P'] = outer([-sp.Rational(1,2),1,0])
    b['S2_P'] = outer([-sp.Rational(1,2),1,0])
    b['S3_P'] = outer([0,1,0])
    b['S1_Q'] = outer([-1,1,0])
    b['S2_Q'] = outer([0,1,0])
    b['S3_Q'] = outer([-sp.Rational(1,2),1,0])
    return b, {'eta_P':sp.Integer(0), 'eta_Q':-sp.Rational(1,4), 'lambda':-sp.Rational(1,4), 'mu':-sp.Rational(1,4)}

def cert_q2():
    b = blank_blocks()
    b['S1_P'] = outer([0,0,1])
    b['S2_P'] = outer([-1,0,1])
    b['S3_P'] = outer([0,0,1])
    b['S0_Q'] = outer([-sp.Rational(1,2),0,1,0,0,0])
    return b, {'eta_P':sp.Integer(0), 'eta_Q':-sp.Rational(1,4), 'lambda':sp.Integer(0), 'mu':sp.Integer(-1)}

def swap_measure_blocks(blocks):
    out = {}
    for i in range(4):
        out[f'S{i}_P'] = blocks[f'S{i}_Q']
        out[f'S{i}_Q'] = blocks[f'S{i}_P']
    return out

def orient_and_scale(blocks, mults, coeff):
    """For coefficient c*f, use c times base certificate if c>=0;
    for c<0 swap P/Q and negate barycentre multipliers."""
    if coeff == 0:
        return blank_blocks(), {'eta_P':0,'eta_Q':0,'lambda':0,'mu':0}
    s = abs(coeff)
    if coeff > 0:
        bb = blocks
        mm = mults.copy()
    else:
        bb = swap_measure_blocks(blocks)
        mm = {'eta_P':mults['eta_Q'], 'eta_Q':mults['eta_P'],
              'lambda':-mults['lambda'], 'mu':-mults['mu']}
    return {k:s*v for k,v in bb.items()}, {k:s*v for k,v in mm.items()}

def build_point(alpha,beta,gamma):
    all_blocks = blank_blocks()
    all_mults = {'eta_P':sp.Integer(0),'eta_Q':sp.Integer(0),'lambda':sp.Integer(0),'mu':sp.Integer(0)}
    certs = [(alpha, cert_p2()), (beta, cert_pq()), (gamma, cert_q2())]
    for coeff, (blocks, mults) in certs:
        bb, mm = orient_and_scale(blocks,mults,coeff)
        for k,v in bb.items(): all_blocks[k] += v
        for k,v in mm.items(): all_mults[k] += v
    return all_blocks, all_mults

def upper_name(block, i, j):
    return f'{block}[{i+1},{j+1}]'

def vector_from_blocks(header, blocks, mults):
    vals=[]
    for name in header:
        if name in mults:
            vals.append(sp.Rational(mults[name]))
            continue
        matched=False
        for block,M in blocks.items():
            if name.startswith(block+'['):
                inside=name[len(block)+1:-1]
                i,j=(int(x)-1 for x in inside.split(','))
                vals.append(sp.Rational(M[i,j])); matched=True; break
        if not matched: raise ValueError(f'Unmapped variable column: {name}')
    return sp.Matrix(vals)

def principal_minors(M):
    n=M.rows
    out=[]
    for r in range(1,n+1):
        for inds in itertools.combinations(range(n),r):
            sub=M.extract(inds,inds)
            d=sp.factor(sub.det())
            out.append((tuple(i+1 for i in inds),d))
    return out

def main():
    with open(K_PATH,newline='') as f: rows=list(csv.reader(f))
    header=rows[0]
    K=sp.Matrix([[sp.Rational(v) for v in row] for row in rows[1:]])
    assert K.shape == (30,82)
    blocks,mults=build_point(ALPHA,BETA,GAMMA)
    x=vector_from_blocks(header,blocks,mults)
    rhs=sp.zeros(30,1)
    rhs[3]=-ALPHA; rhs[4]=-BETA; rhs[5]=-GAMMA
    rhs[18]=ALPHA; rhs[19]=BETA; rhs[20]=GAMMA
    residual=K*x-rhs
    assert all(v==0 for v in residual), f'nonzero residual: {residual}'

    minor_results={}
    for name,M in blocks.items():
        mins=principal_minors(M)
        bad=[(inds,str(d)) for inds,d in mins if d < 0]
        assert len(mins)==(63 if M.rows==6 else 7)
        assert not bad, f'negative principal minor in {name}: {bad[:3]}'
        minor_results[name]={'dimension':M.rows,'principal_minors_checked':len(mins),
                             'negative_minor_count':0,'minimum_minor':str(min(d for _,d in mins))}
    assert sum(v['principal_minors_checked'] for v in minor_results.values())==168

    # Cross-check all eight sign patterns for nonzero coefficients. This guards
    # the P/Q swap rule used for negative objective coefficients.
    sign_patterns_checked = 0
    for signs in itertools.product((-1, 1), repeat=3):
        aa, bbeta, gg = map(sp.Rational, signs)
        bblocks, bmults = build_point(aa, bbeta, gg)
        bx = vector_from_blocks(header, bblocks, bmults)
        brhs = sp.zeros(30, 1)
        brhs[3], brhs[4], brhs[5] = -aa, -bbeta, -gg
        brhs[18], brhs[19], brhs[20] = aa, bbeta, gg
        assert K*bx == brhs, f'sign-pattern stationarity failure: {signs}'
        for bname, BM in bblocks.items():
            for _, det in principal_minors(BM):
                assert det >= 0, f'sign-pattern PSD failure: {signs} / {bname} / {det}'
        sign_patterns_checked += 1

    # Output exact point as a named variable map and exact PSD block matrices.
    point={header[i]:str(x[i]) for i in range(len(header))}
    block_out={name:[[str(M[i,j]) for j in range(M.cols)] for i in range(M.rows)] for name,M in blocks.items()}
    report={
      'title':'Exact canonical feasible-point construction',
      'scope':'NQE_R1_CANONICAL_RECONSTRUCTION_v1.0 only; not historical R2',
      'test_objective_coefficients':{'kappa_A_H':str(ALPHA),'kappa_B_H':str(BETA),'kappa_C_H':str(GAMMA),
        'classification':'DECLARED RATIONAL TEST FIXTURE; not a claim about historical coefficients'},
      'stationarity':{'matrix_shape':[30,82],'rows_checked':30,'exact_zero_residual_rows':30,
        'result':'PASS','rhs_nonzero_rows':{'P:y20':str(-ALPHA),'P:y11':str(-BETA),'P:y02':str(-GAMMA),
          'Q:y20':str(ALPHA),'Q:y11':str(BETA),'Q:y02':str(GAMMA)}},
      'psd':{'blocks_checked':minor_results,'total_principal_minors_checked':168,'negative_principal_minors':0,
        'result':'PASS'},
      'sign_combination_crosscheck':{'nonzero_sign_patterns_checked':sign_patterns_checked,
        'exact_stationarity_rows_per_pattern':30,'exact_principal_minors_per_pattern':168,
        'negative_principal_minors':0,'result':'PASS'},
      'multipliers':{k:str(v) for k,v in mults.items()},
      'objective_value_minus_etaP_minus_etaQ':str(-mults['eta_P']-mults['eta_Q']),
      'limitations':['This is a constructive feasible point for the displayed rational test coefficients only.',
        'It does not establish boundedness, optimality, or feasibility for an unspecified historical objective.',
        'No historical K/RHS, R0/R2 pass, R3 authorization, or Track B-H claim is made.'],
      'exact_point':point,'gram_blocks':block_out
    }
    out_json=OUT/'canonical_feasible_point_exact.json'
    out_json.write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    with open(OUT/'canonical_feasible_point_exact.csv','w',newline='') as f:
        w=csv.writer(f); w.writerow(['variable','exact_value']); w.writerows(point.items())
    # Record exact hashes of the source matrix and outputs.
    def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
    report['source_matrix_sha256']=sha(K_PATH)
    report['csv_sha256']=sha(OUT/'canonical_feasible_point_exact.csv')
    out_json.write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    report['json_sha256_excluded_self_reference']=True
    print(json.dumps({k:report[k] for k in ['title','test_objective_coefficients','stationarity','psd','multipliers','objective_value_minus_etaP_minus_etaQ','limitations','source_matrix_sha256','csv_sha256']},indent=2))

if __name__=='__main__': main()
