#!/usr/bin/env python3
"""Exact-rational canonical stationarity checker for NQE witnesses.

Checks K y = rhs(A_H,B_H,C_H,kappa) over Q. It does not certify PSD,
polynomial-map identities, historical provenance, or global optimality.
"""
from __future__ import annotations
import argparse, csv, json, hashlib, sys
from fractions import Fraction
from pathlib import Path


def read_csv(path):
    with open(path, newline='', encoding='utf-8-sig') as f:
        return list(csv.reader(f))

def q(s):
    s = str(s).strip()
    if not s:
        raise ValueError('empty rational entry')
    return Fraction(s)

def sha256(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for b in iter(lambda:f.read(1<<20),b''): h.update(b)
    return h.hexdigest()

def eval_rhs(expr, pars):
    # Deliberately tiny grammar: constants and signed products of named parameters.
    expr=expr.strip().replace(' ','')
    if expr == '0': return Fraction(0)
    sign=1
    if expr.startswith('-'): sign=-1; expr=expr[1:]
    elif expr.startswith('+'): expr=expr[1:]
    out=Fraction(sign)
    for factor in expr.split('*'):
        if factor in pars: out *= pars[factor]
        else: out *= q(factor)
    return out

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--K', default='K_canonical_exact.csv')
    ap.add_argument('--rhs', default='rhs_canonical_symbolic.csv')
    ap.add_argument('--witness', required=True)
    ap.add_argument('--A_H', default='1')
    ap.add_argument('--B_H', default='1')
    ap.add_argument('--C_H', default='1')
    ap.add_argument('--kappa', default='1')
    ap.add_argument('--json-out', default='stationarity_result.json')
    args=ap.parse_args()
    Kp, Rp, Wp = map(Path, (args.K,args.rhs,args.witness))
    for p in (Kp,Rp,Wp):
        if not p.is_file(): raise FileNotFoundError(f'REQUIRED_INPUT_MISSING: {p}')

    kr=read_csv(Kp); wr=read_csv(Wp); rr=read_csv(Rp)
    if len(kr)!=31 or len(kr[0])!=82: raise ValueError(f'K dimensions invalid: expected 30x82 with header, got {len(kr)-1}x{len(kr[0])}')
    if len(rr)!=31 or rr[0][:3] != ['row','equation','rhs']: raise ValueError('RHS schema/dimensions invalid; expected header plus 30 rows')
    if wr[0][:2] != ['variable','exact_value']: raise ValueError('Witness schema invalid; expected variable,exact_value')
    names=kr[0]
    if len(set(names))!=82: raise ValueError('K variable header contains duplicates')
    witness={}
    for row in wr[1:]:
        if len(row)!=2: raise ValueError(f'malformed witness row: {row}')
        name,val=row
        if name in witness: raise ValueError(f'duplicate witness variable: {name}')
        witness[name]=q(val)
    missing=[n for n in names if n not in witness]
    extra=[n for n in witness if n not in set(names)]
    if missing or extra: raise ValueError(f'witness/header mismatch; missing={missing}, extra={extra}')
    if len(witness)!=82: raise ValueError(f'expected 82 witness variables, got {len(witness)}')
    pars={'A_H':q(args.A_H),'B_H':q(args.B_H),'C_H':q(args.C_H),'kappa':q(args.kappa)}
    if [int(r[0]) for r in rr[1:]] != list(range(1,31)): raise ValueError('RHS row indices are not exactly 1..30 in order')
    if [len(r) for r in kr[1:]] != [82]*30: raise ValueError('K data rows have inconsistent widths')
    residuals=[]; details=[]
    for i,(krow,rrow) in enumerate(zip(kr[1:],rr[1:]),start=1):
        lhs=sum((q(a)*witness[n] for a,n in zip(krow,names)),Fraction(0))
        rhs=eval_rhs(rrow[2],pars)
        res=lhs-rhs
        residuals.append(res)
        details.append({'row':i,'equation':rrow[1],'lhs':str(lhs),'rhs_symbolic':rrow[2],'rhs_evaluated':str(rhs),'residual':str(res),'zero':res==0})
    report={
      'scope':'NQE_R1_CANONICAL_RECONSTRUCTION_v1.0; exact stationarity only',
      'status':'PASS' if all(x==0 for x in residuals) else 'FAIL',
      'equations_checked':len(residuals),'zero_residuals':sum(x==0 for x in residuals),
      'nonzero_residuals':sum(x!=0 for x in residuals),
      'parameters':{k:str(v) for k,v in pars.items()},
      'inputs':{str(p):sha256(p) for p in (Kp,Rp,Wp)},
      'witness_variables':len(witness),'details':details,
      'limitations':['Does not verify PSD/principal minors.','Does not independently verify Gram-to-polynomial identities.','Does not establish historical provenance or historical K/RHS equivalence.','Stationarity feasibility alone does not establish global optimality.']
    }
    out=Path(args.json_out); out.write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(f"STATUS={report['status']}")
    print(f"STATIONARITY_ROWS={report['equations_checked']}")
    print(f"ZERO_RESIDUALS={report['zero_residuals']}")
    print(f"NONZERO_RESIDUALS={report['nonzero_residuals']}")
    print(f"PARAMETERS={json.dumps(report['parameters'],sort_keys=True)}")
    print(f"REPORT={out.resolve()}")
    return 0 if report['status']=='PASS' else 2

if __name__=='__main__':
    try: sys.exit(main())
    except Exception as e:
        print(f'BLOCKED_OR_INVALID_INPUT: {e}',file=sys.stderr); sys.exit(3)
