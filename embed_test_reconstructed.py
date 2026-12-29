#!/usr/bin/env python3
"""Exact-rational Track B certificate checker, reconstructed from available specification.

NOT the missing historical embed_test.py. It independently checks a user-supplied
candidate against the declared canonical SL-10 system. No candidate values are
invented. Requires Python 3 and SymPy.

Usage:
  python embed_test_reconstructed.py --candidate trackb_candidate.json
  python embed_test_reconstructed.py --candidate trackb_candidate.json \
      --K K_raw_canonical.txt --rhs rhs_raw_canonical.txt

Candidate JSON schema: H={A,B,C}, blocks={S0P,S1P,S2P,S3P,S0Q,S1Q,S2Q,S3Q},
eta_P, eta_Q, lambda, mu. Each block is a full symmetric matrix encoded as
rational strings (e.g. "1/2"). Floating-point values are rejected.
"""
from __future__ import annotations
import argparse, hashlib, itertools, json, sys
from pathlib import Path
import sympy as sp

BLOCK_SPECS = [('S0P',6),('S1P',3),('S2P',3),('S3P',3),('S0Q',6),('S1Q',3),('S2Q',3),('S3Q',3)]
Z20 = [3,5,8,10,12,14,15,16,17,20,43,45,48,50,52,54,55,56,57,60]
CASCADE = [18,58,4,9,13,44,49,53]

def sha256(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for chunk in iter(lambda:f.read(1<<20),b''): h.update(chunk)
    return h.hexdigest()

def rational(v, label):
    if isinstance(v, float): raise ValueError(f'{label}: floats forbidden; use exact rational strings')
    if not isinstance(v,(str,int)): raise ValueError(f'{label}: expected integer or rational string')
    try: return sp.Rational(str(v))
    except Exception as e: raise ValueError(f'{label}: invalid rational {v!r}') from e

def parse_block(obj, name, n):
    if name not in obj: raise ValueError(f'missing block {name}')
    rows=obj[name]
    if not isinstance(rows,list) or len(rows)!=n: raise ValueError(f'{name}: expected {n} rows')
    M=sp.zeros(n)
    for i,row in enumerate(rows):
        if not isinstance(row,list) or len(row)!=n: raise ValueError(f'{name}[{i}]: expected {n} entries')
        for j,v in enumerate(row): M[i,j]=rational(v,f'{name}[{i},{j}]')
    if M != M.T: raise ValueError(f'{name}: matrix is not exactly symmetric')
    return M

def upper(M): return [M[i,j] for i in range(M.rows) for j in range(i,M.cols)]
def all_principal_minors(M):
    for k in range(1,M.rows+1):
        for idx in itertools.combinations(range(M.rows),k):
            yield idx, sp.factor(M.extract(idx,idx).det())

def load_system(Kpath,rpath,H):
    K=sp.Matrix(eval_matrix_text(Kpath))
    rhs=sp.Matrix(eval_matrix_text(rpath))
    syms={s:sp.Symbol(s) for s in ('A_H','B_H','C_H','A','B','C')}
    subs={syms['A_H']:H['A'],syms['B_H']:H['B'],syms['C_H']:H['C'],syms['A']:H['A'],syms['B']:H['B'],syms['C']:H['C']}
    return K, rhs.subs(subs)

def eval_matrix_text(path):
    # Matrix files are SymPy Matrix([...]) expressions with trusted local archive content.
    # Parse only rational/integer matrices and the known H parameter names; no eval().
    txt=Path(path).read_text(encoding='utf-8').strip()
    import re
    m=re.fullmatch(r'Matrix\((\[.*\])\)',txt,re.S)
    if not m: raise ValueError(f'unsupported matrix serialization: {path}')
    rows=sp.sympify(m.group(1),locals={'A_H':sp.Symbol('A_H'),'B_H':sp.Symbol('B_H'),'C_H':sp.Symbol('C_H'),'A':sp.Symbol('A'),'B':sp.Symbol('B'),'C':sp.Symbol('C')}, evaluate=False)
    return rows

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--candidate',required=True)
    ap.add_argument('--K',default='K_raw_canonical.txt')
    ap.add_argument('--rhs',default='rhs_raw_canonical.txt')
    ap.add_argument('--report',default='embed_test_reconstructed_report.json')
    args=ap.parse_args()
    report={'checker':'embed_test_reconstructed.py','status':'BLOCKED','historical_identity':'NOT CLAIMED',
            'arithmetic':'SymPy exact rationals only; floating-point inputs rejected',
            'scope':'candidate checker against declared canonical SL-10 system; not historical provenance or R2',
            'candidate_file':args.candidate,'checks':{},'gate_effect':'NONE'}
    try:
        raw=json.loads(Path(args.candidate).read_text(encoding='utf-8'))
        H={k:rational(raw.get('H',{}).get(k),f'H.{k}') for k in ('A','B','C')}
        blocks={name:parse_block(raw.get('blocks',{}),name,n) for name,n in BLOCK_SPECS}
        multipliers={k:rational(raw.get(k),k) for k in ('eta_P','eta_Q','lambda','mu')}
        x=[]
        for name,n in BLOCK_SPECS: x.extend(upper(blocks[name]))
        x += [multipliers['eta_P']]
        # block ordering above is P's four blocks, then Q's four blocks; this places eta_P too late,
        # so assemble in canonical per-measure order explicitly below.
        x=[]
        for measure in ('P','Q'):
            for block in (f'S0{measure}',f'S1{measure}',f'S2{measure}',f'S3{measure}'):
                x.extend(upper(blocks[block]))
            x.append(multipliers[f'eta_{measure}'])
        x += [multipliers['lambda'],multipliers['mu']]
        if len(x)!=82: raise ValueError(f'variable vector has {len(x)} entries, expected 82')
        Kpath=Path(args.K); rpath=Path(args.rhs)
        K,rhs=load_system(Kpath,rpath,H)
        if K.shape!=(30,82) or rhs.shape!=(30,1): raise ValueError(f'canonical system shapes unexpected: K={K.shape}, rhs={rhs.shape}')
        residual=K*sp.Matrix(x)-rhs
        nonzero=[{'row':i,'residual':str(v)} for i,v in enumerate(residual) if v!=0]
        report['H']={k:str(v) for k,v in H.items()}
        report['input_hashes']={'candidate_sha256':sha256(args.candidate),'K_sha256':sha256(Kpath),'rhs_sha256':sha256(rpath)}
        report['checks']['stationarity']={'rows':30,'exact_zero_residuals':30-len(nonzero),'nonzero_residuals':nonzero,'pass':not nonzero}
        # Report structural-zero coordinates as diagnostics only; no R3 authorization implied.
        report['checks']['structural_zero_diagnostics']={'Z20':{str(i):str(x[i]) for i in Z20},'cascade':{str(i):str(x[i]) for i in CASCADE},'all_Z20_zero':all(x[i]==0 for i in Z20),'all_cascade_zero':all(x[i]==0 for i in CASCADE),'authorization':'DIAGNOSTIC ONLY; R3 remains OPEN / UNVERIFIED'}
        minors=[]; bad=[]
        for name,M in blocks.items():
            count=0; negative=[]
            for idx,det in all_principal_minors(M):
                count+=1
                if det<0: negative.append({'indices':[i for i in idx],'determinant':str(det)})
            minors.append({'block':name,'dimension':M.rows,'principal_minor_count':count,'negative_count':len(negative),'negative_minors':negative,'pass':not negative})
            bad.extend([{'block':name,**v} for v in negative])
        report['checks']['principal_minors']={'expected_total':168,'actual_total':sum(m['principal_minor_count'] for m in minors),'blocks':minors,'negative_count':len(bad),'pass':sum(m['principal_minor_count'] for m in minors)==168 and not bad}
        report['checks']['objective']={'formula':'-eta_P - eta_Q','value':str(-multipliers['eta_P']-multipliers['eta_Q']),'reported_target_25_64':(-multipliers['eta_P']-multipliers['eta_Q']==sp.Rational(25,64))}
        report['status']='PASS_WITHIN_DECLARED_CANONICAL_CANDIDATE_SCOPE' if report['checks']['stationarity']['pass'] and report['checks']['principal_minors']['pass'] else 'FAIL_CANDIDATE_CHECKS'
        report['gate_effect']='NONE; R0/R1/R2/R3 and Track B governance states unchanged'
    except Exception as e:
        report['status']='BLOCKED_INPUT_MISSING_OR_INVALID'
        report['error']=f'{type(e).__name__}: {e}'
        report['gate_effect']='NONE'
    Path(args.report).write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(report,indent=2))
    return 0 if report['status']=='PASS_WITHIN_DECLARED_CANONICAL_CANDIDATE_SCOPE' else 2
if __name__=='__main__': sys.exit(main())
