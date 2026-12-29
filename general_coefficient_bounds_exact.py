#!/usr/bin/env python3
"""Exact rational comparison of generalized Track B-C bounds.

Scope: NQE_R1_CANONICAL_RECONSTRUCTION_v1.0 only. Uses the existing explicit
rank-one basis certificates and canonical 30x82 stationarity matrix. No historical
reduced chart or historical coefficient claim is used.
"""
from __future__ import annotations
import csv, itertools, json, hashlib
from pathlib import Path
import sympy as sp
import construct_canonical_feasible_point as cp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent / 'NQE_R1_CANONICAL_RECONSTRUCTION_v1.0'
K_PATH = ROOT / 'results' / 'K_canonical_exact.csv'
OUT_JSON = HERE / 'general_coefficient_bounds_exact.json'
OUT_MD = HERE / 'general_coefficient_bounds_exact.md'


def lower_bound(a,b,g):
    # Edge curvature bounds plus the interior mixed finite difference.
    return max(abs(a), abs(g), abs(a-b+g))/4, abs(b)/8

def lower_bound_max(a,b,g):
    x,y=lower_bound(a,b,g)
    return max(x,y)

def upper_bound(a,b,g):
    # Explicit sum of the three oriented rank-one basis certificates.
    return (abs(a)+abs(b)+abs(g))/4

def det_checks(blocks):
    total=0; negative=[]
    for name,M in blocks.items():
        for r in range(1,M.rows+1):
            for inds in itertools.combinations(range(M.rows),r):
                d=sp.factor(M.extract(inds,inds).det())
                total += 1
                if d < 0: negative.append((name, tuple(i+1 for i in inds), str(d)))
    return total, negative

def verify_point(K, header, a,b,g, check_minors=True):
    blocks,mults=cp.build_point(a,b,g)
    x=cp.vector_from_blocks(header,blocks,mults)
    rhs=sp.zeros(30,1)
    rhs[3],rhs[4],rhs[5] = -a,-b,-g
    rhs[18],rhs[19],rhs[20] = a,b,g
    residual=K*x-rhs
    assert all(v==0 for v in residual), f"stationarity failure {(a,b,g)}: {residual}"
    objective=sp.factor(-mults['eta_P']-mults['eta_Q'])
    assert objective == upper_bound(a,b,g), (objective, upper_bound(a,b,g))
    nmin=0; neg=[]
    if check_minors:
        nmin,neg=det_checks(blocks)
        assert nmin==168, nmin
        assert not neg, neg[:3]
    return {'coefficients':[str(a),str(b),str(g)],
            'lower_bound':str(lower_bound_max(a,b,g)),
            'upper_bound':str(upper_bound(a,b,g)),
            'witness_objective':str(objective),
            'gap':str(sp.factor(upper_bound(a,b,g)-lower_bound_max(a,b,g))),
            'stationarity_rows':30,'exact_zero_residuals':30,
            'principal_minors_checked':nmin,
            'negative_principal_minors':len(neg)}

def main():
    with open(K_PATH,newline='') as f: rows=list(csv.reader(f))
    header=rows[0]
    K=sp.Matrix([[sp.Rational(v) for v in row] for row in rows[1:]])
    assert K.shape==(30,82)

    a,b,g=sp.symbols('alpha beta gamma', real=True)
    p,q=sp.symbols('p q', real=True)
    f=a*p**2+b*p*q+g*q**2
    D=2*f+sp.symbols('u')*p+sp.symbols('v')*q+sp.symbols('w')
    # Exact finite-difference identities, affine coefficients cancel.
    u,v,w=sp.symbols('u v w')
    D=2*f+u*p+v*q+w
    identities={
      'alpha_edge':sp.factor(D.subs({p:1,q:0})-2*D.subs({p:sp.Rational(1,2),q:0})+D.subs({p:0,q:0})),
      'gamma_edge':sp.factor(D.subs({p:0,q:1})-2*D.subs({p:0,q:sp.Rational(1,2)})+D.subs({p:0,q:0})),
      'opposite_edge_curvature':sp.factor((D.subs({p:1,q:0})+D.subs({p:0,q:1}))/2-D.subs({p:sp.Rational(1,2),q:sp.Rational(1,2)})),
      'mixed_difference':sp.factor(D.subs({p:sp.Rational(1,2),q:sp.Rational(1,2)})-D.subs({p:sp.Rational(1,2),q:0})-D.subs({p:0,q:sp.Rational(1,2)})+D.subs({p:0,q:0}))}
    expected={'alpha_edge':a,'gamma_edge':g,'opposite_edge_curvature':(a-b+g)/2,'mixed_difference':b/2}
    assert all(sp.simplify(identities[k]-expected[k]) == 0 for k in identities), (identities,expected)

    samples=[(2,-3,5),(1,0,0),(0,1,0),(0,0,-2),(1,1,1),(2,2,2),(-2,3,-4),(sp.Rational(1,2),sp.Rational(-3,2),sp.Rational(7,3)),(0,0,0)]
    results=[verify_point(K,header,*map(sp.Rational,trip)) for trip in samples]
    payload={
      'title':'General rational coefficient bounds for canonical Track B-C',
      'scope':'NQE_R1_CANONICAL_RECONSTRUCTION_v1.0 only; not historical Track B-H',
      'lower_bound_formula':'max(abs(alpha), abs(gamma), abs(alpha-beta+gamma))/4, abs(beta)/8, combined by maximum',
      'upper_bound_formula':'(abs(alpha)+abs(beta)+abs(gamma))/4',
      'bound_statement':'L(alpha,beta,gamma) <= inf J <= U(alpha,beta,gamma)',
      'finite_difference_identities':{k:str(v) for k,v in identities.items()},
      'exact_canonical_matrix_shape':list(K.shape),
      'sample_count':len(results),'sample_results':results,
      'fixture_optimum':{'coefficients':['2','-3','5'],'lower_bound':'5/2','upper_bound':'5/2','status':'PROVED: bounds coincide and existing exact witness attains'},
      'general_optimum_status':'OPEN unless the generalized lower and upper bounds coincide or a sharper certificate is obtained',
      'historical_gates':'UNCHANGED: R0 BLOCKED; R1 PARTIAL; R2 NOT PASSED; R3 OPEN/UNVERIFIED; Track B-H PAUSED/FROZEN; no gate promotion',
      'source_K_sha256':hashlib.sha256(K_PATH.read_bytes()).hexdigest(),
      'verification':'PASS: symbolic finite-difference identities; exact stationarity and all 168 principal minors for each listed sample'
    }
    OUT_JSON.write_text(json.dumps(payload,indent=2)+'\n')
    md='''# General coefficient bounds: exact canonical Track B-C\n\n**Scope:** `NQE_R1_CANONICAL_RECONSTRUCTION_v1.0` only. Historical Track B-H remains frozen.\n\nFor \(f(p,q)=\\alpha p^2+\\beta pq+\\gamma q^2\), the canonical identities imply \(D=\\Phi_Q-\\Phi_P=2f+\\ell\), where \(\\ell\) is affine. Since \(\\Phi_P,\\Phi_Q\\geq0\) and \(J=\\Phi_P+\\Phi_Q\), \(|D|\\leq J\) on the simplex.\n\nExact finite differences give\n\n\\[\n\\begin{aligned}\nD(1,0)-2D(1/2,0)+D(0,0)&=\\alpha,\\\\\nD(0,1)-2D(0,1/2)+D(0,0)&=\\gamma,\\\\\n\\frac{D(1,0)+D(0,1)}2-D(1/2,1/2)&=\\frac{\\alpha-\\beta+\\gamma}{2},\\\\\nD(1/2,1/2)-D(1/2,0)-D(0,1/2)+D(0,0)&=\\frac{\\beta}{2}.\n\\end{aligned}\n\\]\n\nUsing \(|D|\\leq J\), these yield the generalized exact lower bound\n\n\\[\nL=\\max\\left\\{\\frac{|\\alpha|}{4},\\frac{|\\gamma|}{4},\\frac{|\\alpha-\\beta+\\gamma|}{4},\\frac{|\\beta|}{8}\\right\\}.\n\\]\n\nThe constructive rank-one basis certificates combine to give the exact feasible witness upper bound\n\n\\[U=\\frac{|\\alpha|+|\\beta|+|\\gamma|}{4}.\n\\]\n\nThus \(L\\leq\\inf J\\leq U\). For \((2,-3,5)\), \(L=U=5/2\), proving the exact attained fixture optimum. For general triples, this bound comparison is a valid bracket; it does not by itself prove the exact optimum when \(L<U\).\n\n## Exact sample checks\n\n'''
    for r in results:
        md += f"- Coefficients `{tuple(r['coefficients'])}`: lower `{r['lower_bound']}`, witness/upper `{r['upper_bound']}`, gap `{r['gap']}`; stationarity 30/30 exact; principal minors {r['principal_minors_checked']}/168 checked; negatives {r['negative_principal_minors']}.\n"
    md += '\n**Governance:** R0 BLOCKED; R1 PARTIAL; R2 NOT PASSED; R3 OPEN/UNVERIFIED; Track B-H PAUSED/FROZEN; no gate promotion.\n'
    OUT_MD.write_text(md)
    print(json.dumps({'result':'PASS','json':str(OUT_JSON),'markdown':str(OUT_MD),'samples':len(results),'identities':{k:str(v) for k,v in identities.items()},'sample_results':results},indent=2))

if __name__=='__main__': main()
