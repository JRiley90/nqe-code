#!/usr/bin/env python3
"""Exact-Q canonical-to-archived-RREF comparison; no archived RREF used to construct K."""
from pathlib import Path
import importlib.util, re, json, sys, hashlib, platform
import sympy as sp
BASE=Path(__file__).resolve().parent
PKG=BASE/'pkg'
REF=BASE/'stage3a7_rational_reduction(3).txt'
spec=importlib.util.spec_from_file_location('sl10_exact_verifier', PKG/'sl10_exact_verifier.py')
sl10=importlib.util.module_from_spec(spec); spec.loader.exec_module(sl10)
A,B,C=sp.symbols('A_H B_H C_H')
# Reference uses A/B/C as un-subscripted symbolic parameters.
Ar,Br,Cr=sp.symbols('A B C')

def parse_ref(path):
    txt=path.read_text()
    rows=[]
    for line in txt.splitlines():
        m=re.match(r'row\s+(\d+):\s*(.*)$', line.strip())
        if not m: continue
        vec=[sp.Integer(0)]*83
        body=m.group(2)
        parts=body.split('|')
        for part in parts:
            for item in part.split():
                col,val=item.split(':',1)
                vec[int(col)]=sp.sympify(val, locals={'A':Ar,'B':Br,'C':Cr})
        rows.append((int(m.group(1)),vec))
    return txt, [v for _,v in sorted(rows)]

def pivots_from_ref(txt):
    m=re.search(r'Pivot columns \(0-based\):\s*(.*)',txt)
    return [int(x.strip()) for x in m.group(1).split(',')]

def canon(expr): return sp.factor(sp.together(expr))

def compare(kappa):
    names,row_names,xs,K,b,D,syms,obj=sl10.construct(sp.Rational(kappa))
    # Confirm raw and normalized systems have identical row space; scale both coefficient and RHS.
    scales={2,3,4,5,6,7,8,9,10,12,13,14}
    W=sp.diag(*[sp.Rational(1,2) if (i%15)+1 in scales else sp.Integer(1) for i in range(30)])
    Kn=W*K; bn=W*b
    # RREF of augmented system. K has rational entries; symbolic parameters occur only in RHS.
    aug=Kn.row_join(bn)
    rr,piv=aug.rref(simplify=True)
    txt,ref_rows=parse_ref(REF)
    diffs=[]; coefficient_mismatch_count=0; rhs_mismatch_count=0
    if len(ref_rows)!=30: diffs.append({'type':'reference_row_count','got':len(ref_rows),'expected':30})
    # Compare all coefficient and symbolic RHS entries. Map canonical A_H/B_H/C_H to archived A/B/C.
    subs={syms[0]:Ar,syms[1]:Br,syms[2]:Cr}
    # symbols tuple is (A_H,B_H,C_H)
    for i in range(min(30,len(ref_rows))):
        rv=ref_rows[i]
        for j in range(83):
            got=canon(rr[i,j].subs(subs))
            exp=canon(rv[j])
            if sp.simplify(got-exp)!=0:
                if j < 82: coefficient_mismatch_count += 1
                else: rhs_mismatch_count += 1
                diffs.append({'row_1based':i+1,'column_0based':j if j<82 else 'RHS','canonical':str(got),'archived':str(exp)})
    piv_cols=[p for p in piv if p<82]
    ref_piv=pivots_from_ref(txt)
    return {
      'kappa':str(kappa),'K_shape':list(K.shape),'normalized_shape':list(Kn.shape),
      'rank_K_Q':int(K.rank()),'nullity':82-int(K.rank()),
      'augmented_rref_pivot_columns_including_rhs':list(piv),
      'coefficient_pivot_columns':piv_cols,'archived_pivot_columns':ref_piv,
      'pivot_columns_match':piv_cols==ref_piv,
      'coefficient_rref_all_30x82_match':coefficient_mismatch_count==0,
      'coefficient_entry_mismatch_count':coefficient_mismatch_count,
      'symbolic_rhs_all_30_match':rhs_mismatch_count==0,
      'symbolic_rhs_entry_mismatch_count':rhs_mismatch_count,
      'total_entry_mismatch_count':coefficient_mismatch_count+rhs_mismatch_count,
      'mismatches':diffs,
      'rref_rows_compared':min(30,len(ref_rows)),
      'status':'PASS_EXACT_RREF_MATCH' if not diffs and piv_cols==ref_piv else 'MISMATCH'
    }

if __name__=='__main__':
    report={'protocol':'Canonical-to-Archive Exact-Rational RREF Comparison','reference':REF.name,
      'method':'Construct K and RHS from declared polynomial/Gram pairings; apply declared W row scaling to both K and RHS; exact SymPy RREF over Q with symbolic RHS; compare all 30x82 coefficient entries and 30 RHS entries to archived sparse augmented RREF.',
      'archived_reference_used_for_construction':False,'objective_scaling_branches':[]}
    for k in (sp.Integer(1),sp.Rational(1,2)):
        report['objective_scaling_branches'].append(compare(k))
    report['gate_status']={'R0':'BLOCKED','R1':'PARTIAL','R2':'NOT PASSED; historical unreduced inputs unavailable','R3':'OPEN / UNVERIFIED','Track B':'PAUSED','gate_promotion':'NONE','archive_baseline':'v4.61.8-CANDIDATE'}
    out=BASE/'canonical_archive_comparison_report.json'
    out.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))
    sys.exit(0 if all(x['status']=='PASS_EXACT_RREF_MATCH' for x in report['objective_scaling_branches'] if x['kappa']=='1') else 1)
