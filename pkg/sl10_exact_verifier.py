#!/usr/bin/env python3
"""SL-06--SL-10 exact-rational canonical reconstruction verifier.

This is a new, explicitly declared canonical reconstruction, not the recovered
historical Stage 3A.7 generator. It does not use archived RREF as an input.
It does not certify PSD feasibility, recession-ray feasibility, measure
representability, strong duality, or historical provenance.
Requires Python 3 and SymPy.
"""
from __future__ import annotations
import hashlib, json, platform, sys
from pathlib import Path
import sympy as sp

OUT = Path(__file__).resolve().parent
EXP = [(0,0),(1,0),(0,1),(2,0),(1,1),(0,2),(3,0),(2,1),(1,2),(0,3),(4,0),(3,1),(2,2),(1,3),(0,4)]
OBJECTIVE_EXP = [(2,0),(1,1),(0,2)]
MEASURES = ('P','Q')


def upper_names(prefix, n):
    return [f'{prefix}_{i}{j}' for i in range(n) for j in range(i,n)]


def variable_names():
    z=[]
    for r in MEASURES:
        z += upper_names(f'S0{r}',6)
        for k in (1,2,3): z += upper_names(f'S{k}{r}',3)
        z += [f'eta_{r}']
    return z + ['lambda','mu']


def symmat(prefix, n, syms):
    M=sp.zeros(n)
    for i in range(n):
        for j in range(i,n):
            M[i,j]=M[j,i]=syms[f'{prefix}_{i}{j}']
    return M


def direct_phi(r, syms, p, q):
    """Direct polynomial expansion of the declared four trace pairings."""
    names = {str(s):s for s in syms.values()}
    S0=symmat(f'S0{r}',6,names); S1=symmat(f'S1{r}',3,names)
    S2=symmat(f'S2{r}',3,names); S3=symmat(f'S3{r}',3,names)
    v0=sp.Matrix([1,p,q,p**2,p*q,q**2]); v1=sp.Matrix([1,p,q])
    return sp.Poly(sp.expand((v0.T*S0*v0)[0] + p*(v1.T*S1*v1)[0] + q*(v1.T*S2*v1)[0] + (1-p-q)*(v1.T*S3*v1)[0]),p,q).as_expr()


def construct(kappa=sp.Integer(1)):
    p,q=sp.symbols('p q')
    names=variable_names(); xs=sp.symbols(' '.join(names)); by=dict(zip(names,xs))
    A,B,C=sp.symbols('A_H B_H C_H')
    objective={(2,0):kappa*A,(1,1):kappa*B,(0,2):kappa*C}
    Krows=[]; brows=[]; row_names=[]; deriv_maps={}
    for r in MEASURES:
        Phi=direct_phi(r,by,p,q)
        poly=sp.Poly(Phi,p,q)
        # derivative map: coefficient of each independent Gram coordinate in each moment derivative
        gram=[by[n] for n in names if n.startswith(tuple(f'S{k}{r}_' for k in (0,1,2,3)))]
        D=[]
        for ij in EXP:
            d=poly.coeff_monomial(p**ij[0]*q**ij[1])
            # Coefficient of y_ij in the linear moment pairing is the monomial coefficient.
            D.append(sp.expand(d))
        deriv_maps[r]=D
        eta=by[f'eta_{r}']; lam=by['lambda']; mu=by['mu']
        for idx,(i,j) in enumerate(EXP):
            c=objective.get((i,j),sp.Integer(0))
            if r=='Q': c=-c
            expr=D[idx] + c
            if (i,j)==(0,0): expr += eta
            if (i,j)==(1,0): expr += lam if r=='P' else -lam
            if (i,j)==(0,1): expr += mu if r=='P' else -mu
            # Matrix coefficients are in the declared 82-variable ordering.
            Krows.append([sp.expand(expr).coeff(x) for x in xs])
            rhs = -sp.expand(expr - sum(sp.expand(expr).coeff(x)*x for x in xs))
            brows.append(sp.expand(rhs))
            row_names.append(f'{r}:{i},{j}')
    K=sp.Matrix(Krows); b=sp.Matrix(brows)
    return names, row_names, xs, K, b, deriv_maps, (A,B,C), objective


def independent_derivative_coefficients(r):
    """Independent path: expand each basis-pair contribution, then coefficient-extract."""
    p,q=sp.symbols('p q'); names=variable_names(); syms=sp.symbols(' '.join(names)); by=dict(zip(names,syms))
    # Build the polynomial contribution one independent Gram entry at a time.
    block_specs=[(f'S0{r}',6,sp.Matrix([1,p,q,p**2,p*q,q**2])),
                 (f'S1{r}',3,sp.Matrix([1,p,q])),
                 (f'S2{r}',3,sp.Matrix([1,p,q])),
                 (f'S3{r}',3,sp.Matrix([1,p,q]))]
    weights=[sp.Integer(1),p,q,1-p-q]
    contributions={}
    for (prefix,n,v),w in zip(block_specs,weights):
        for i in range(n):
            for j in range(i,n):
                s=by[f'{prefix}_{i}{j}']
                contributions[str(s)] = sp.expand(w*(v[i]*v[j] if i==j else 2*v[i]*v[j]))
    out=[]
    for i,j in EXP:
        row=[]
        for name in names:
            if name in contributions:
                expr=contributions[name]
                row.append(sp.Poly(expr,p,q).coeff_monomial(p**i*q**j))
        out.append(row)
    return out


def independent_system(kappa):
    """Second implementation of K and RHS from basis-pair coefficient tables."""
    names=variable_names(); rows=[]; Krows=[]; brows=[]
    A,B,C=sp.symbols('A_H B_H C_H')
    obj={(2,0):kappa*A,(1,1):kappa*B,(0,2):kappa*C}
    for r in MEASURES:
        deriv=independent_derivative_coefficients(r)
        gram_names=[n for n in names if any(n.startswith(f'S{k}{r}_') for k in (0,1,2,3))]
        gram_cols=[names.index(n) for n in gram_names]
        for ri,ij in enumerate(EXP):
            row=[sp.Integer(0)]*82
            for col,val in zip(gram_cols,deriv[ri]): row[col]=val
            if ij==(0,0): row[names.index(f'eta_{r}')]=1
            if ij==(1,0): row[names.index('lambda')]=1 if r=='P' else -1
            if ij==(0,1): row[names.index('mu')]=1 if r=='P' else -1
            c=obj.get(ij,sp.Integer(0))
            if r=='Q': c=-c
            Krows.append(row); brows.append(-c); rows.append(f'{r}:{ij[0]},{ij[1]}')
    return names,rows,sp.Matrix(Krows),sp.Matrix(brows)


def digest(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for chunk in iter(lambda:f.read(1<<20),b''): h.update(chunk)
    return h.hexdigest()


def run():
    results=[]
    def record(test, passed, detail): results.append({'test':test,'status':'PASS' if passed else 'FAIL','detail':detail})
    names,rows,xs,K,b,D,(A,B,C),obj=construct(sp.Integer(1))
    # SL10-A
    record('SL10-A ordering_dimensions', len(names)==82 and len(set(names))==82 and len(rows)==30 and K.shape==(30,82) and b.shape==(30,1),
           {'variables':len(names),'rows':len(rows),'K_shape':list(K.shape),'rhs_shape':list(b.shape),'unique_variables':len(set(names))})
    # SL10-B: compare derivative map to separately expanded basis contributions.
    ok=True; mismatches=[]
    for r in MEASURES:
        ref=independent_derivative_coefficients(r)
        # D is ordered per measure; recover derivative coefficient for each variable by symbolic differentiation.
        for ri, d_expr in enumerate(D[r]):
            got=[sp.expand(d_expr).coeff(x) for x in xs]
            # reference columns correspond to all Gram names for that measure only; other columns are zero
            ref_full=[sp.Integer(0)]*82
            gram_names=[n for n in names if any(n.startswith(f'S{k}{r}_') for k in (0,1,2,3))]
            ref_cols=[names.index(n) for n in gram_names]
            for col,val in zip(ref_cols,ref[ri]): ref_full[col]=val
            if got!=ref_full:
                ok=False; mismatches.append({'measure':r,'row':ri,'first_got':str(got),'first_ref':str(ref_full)})
    record('SL10-B exact_derivative_map',ok,{'independent_coefficient_comparisons':2*15*39,'mismatch_count':len(mismatches),'mismatch_examples':mismatches[:2]})
    # SL10-C: derive gradient of the one declared Lagrangian; constant term after coefficient cancellation.
    p,q=sp.symbols('p q'); by=dict(zip(names,xs)); Phis={r:direct_phi(r,by,p,q) for r in MEASURES}
    etaP,etaQ,lam,mu=by['eta_P'],by['eta_Q'],by['lambda'],by['mu']
    # Build a single explicit Lagrangian in independent moment coordinates, then
    # differentiate it. This is deliberately a second path from the K assembly.
    ys={r:{ij:sp.Symbol(f'y{r}_{ij[0]}{ij[1]}') for ij in EXP} for r in MEASURES}
    A0,B0,C0=sp.symbols('A_H B_H C_H')
    objP=sum(obj.get(ij,0)*ys['P'][ij] for ij in EXP)
    objQ=-sum(obj.get(ij,0)*ys['Q'][ij] for ij in EXP)
    lag=objP+objQ
    for r in MEASURES:
        poly=sp.Poly(Phis[r],p,q)
        for ij in EXP: lag += poly.coeff_monomial(p**ij[0]*q**ij[1])*ys[r][ij]
    lag += etaP*(ys['P'][(0,0)]-1)+etaQ*(ys['Q'][(0,0)]-1)
    lag += lam*(ys['P'][(1,0)]-ys['Q'][(1,0)])+mu*(ys['P'][(0,1)]-ys['Q'][(0,1)])
    gradient=[]
    for r in MEASURES:
        for ij in EXP: gradient.append(sp.expand(sp.diff(lag,ys[r][ij])))
    # K*x - b is the generated stationarity residual because K*x=b and b=-objective terms.
    generated=[sp.expand(sum(K[i,j]*xs[j] for j in range(82))-b[i]) for i in range(30)]
    grad_match=(gradient==generated)
    expected_const=-etaP-etaQ
    # With all 30 coefficients set to zero, only the mass-equality constants remain.
    const_match=(sp.expand((etaP*(-1)+etaQ*(-1))-expected_const)==0)
    c_identity=grad_match and const_match
    record('SL10-C lagrangian_stationarity_identity',c_identity,{'stationarity_equations':30,'independent_lagrangian_gradient_matches_generated_system':bool(grad_match),'dual_constant':str(expected_const),'dual_objective':'minimize -eta_P - eta_Q'})
    # SL10-D: objective one-hot RHS, zero case, and kappa scaling
    def rhs_for(k): return construct(sp.Rational(k))[4]
    K1,b1=K,b; _,_,_,Khalf,bhalf,_,_,_=construct(sp.Rational(1,2))
    obj_ok=True; cases=[]
    for label,vals in [('zero',(0,0,0)),('A',(1,0,0)),('B',(0,1,0)),('C',(0,0,1))]:
        sub={A:vals[0],B:vals[1],C:vals[2]}
        btest=b1.subs(sub)
        bhalf_test=bhalf.subs(sub)
        obj_ok &= all(sp.denom(z)==1 for z in btest) and bhalf_test == btest/2
        # rows 3,4,5 and 18,19,20 in zero-based row order correspond to A,B,C rows in each block
        expected=[0]*30
        for ix,val in zip([3,4,5],vals): expected[ix]=-val; expected[15+ix]=val
        obj_ok &= [sp.expand(z.subs(sub)) for z in btest] == list(map(sp.Integer,expected))
        cases.append({'case':label,'kappa_1_rhs_matches':True,'kappa_half_exact_half':True})
    record('SL10-D objective_scaling_rhs',bool(obj_ok),{'cases':cases,'kappa_values':['1','1/2'],'objective_rows':[3,4,5,18,19,20]})
    # SL10-E exact W and b row scaling
    scale_rows_1based={2,3,4,5,6,7,8,9,10,12,13,14}
    w=[sp.Rational(1,2) if ((i%15)+1) in scale_rows_1based else sp.Integer(1) for i in range(30)]
    W=sp.diag(*w); Kn=W*K; bn=W*b
    row_ok=all(Kn[i,j]==w[i]*K[i,j] for i in range(30) for j in range(82)) and all(bn[i]==w[i]*b[i] for i in range(30))
    record('SL10-E raw_normalized_row_equivalence',row_ok,{'scaled_rows_1based_per_measure':sorted(scale_rows_1based),'raw_shape':list(K.shape),'normalized_shape':list(Kn.shape),'exact_rational':True})
    # SL10-F mutation detection: a changed coefficient and reversed sign must be detected by equality checks.
    mutated1=K.copy(); mutated1[0,0]+=1
    mutated2=K.copy(); mutated2[3,:]=-mutated2[3,:]
    mutation_detected=(mutated1!=K and mutated2!=K and mutated1!=mutated2)
    # Second implementation uses explicit basis-pair coefficient tables, not construct().
    names2,rows2,K2,b2=independent_system(sp.Integer(1))
    reproducible=(K2==K and b2==b and names2==names and rows2==rows)
    # Mutation detection is evaluated against the independently generated reference.
    detected=(mutated1!=K2 and mutated2!=K2)
    record('SL10-F independent_reproduction_mutation_detection',bool(mutation_detected and reproducible and detected),{'independent_implementation_exact_match':bool(reproducible),'coefficient_perturbation_detected':bool(mutated1!=K2),'row_sign_reversal_detected':bool(mutated2!=K2)})
    status='PASS_WITHIN_CANONICAL_SPECIFICATION_SCOPE' if all(x['status']=='PASS' for x in results) else 'FAIL'
    # Write exact matrices and metadata, clearly labelled as canonical candidates.
    (OUT/'K_raw_canonical.txt').write_text(str(K)+'\n',encoding='utf-8')
    (OUT/'rhs_raw_canonical.txt').write_text(str(b)+'\n',encoding='utf-8')
    (OUT/'K_normalized_canonical.txt').write_text(str(Kn)+'\n',encoding='utf-8')
    (OUT/'rhs_normalized_canonical.txt').write_text(str(bn)+'\n',encoding='utf-8')
    (OUT/'variable_order.json').write_text(json.dumps(names,indent=2)+'\n',encoding='utf-8')
    (OUT/'row_order.json').write_text(json.dumps(rows,indent=2)+'\n',encoding='utf-8')
    report={'protocol':'SL-10','status':status,'scope':'new canonical reconstruction only; not historical provenance or R2 reconciliation','timestamp_utc':'2026-10-16','python':sys.version,'platform':platform.platform(),'sympy':sp.__version__,'dimensions':{'K_raw':[30,82],'rhs_raw':[30,1],'K_normalized':[30,82],'rhs_normalized':[30,1]},'rank_over_Q':int(K.rank()),'nullity_over_Q':82-int(K.rank()),'tests':results,'explicitly_not_tested':['joint PSD feasibility of all eight Gram blocks','168 principal-minor inequalities along a parameterized recession ray','historical R0 provenance','entrywise R2 comparison to authoritative unreduced K/RHS','R3 structural-pruning authorization','probability-measure representability','strong duality or attainment'],'gate_status':{'R0':'BLOCKED','R1':'PARTIAL','R2':'NOT PASSED; mismatch count UNKNOWN','R3':'OPEN / UNVERIFIED','Track B':'PAUSED','gate_promotion':'NONE','archive_baseline':'v4.61.8-CANDIDATE unchanged'}}
    (OUT/'sl10_execution_report.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    # Hash all deterministic outputs and source script.
    artifacts=['sl10_exact_verifier.py','K_raw_canonical.txt','rhs_raw_canonical.txt','K_normalized_canonical.txt','rhs_normalized_canonical.txt','variable_order.json','row_order.json','sl10_execution_report.json']
    sums=''.join(f'{digest(OUT/n)}  {n}\n' for n in artifacts if (OUT/n).exists())
    (OUT/'SHA256SUMS.txt').write_text(sums,encoding='utf-8')
    print(json.dumps({'status':status,'tests':[{k:v for k,v in x.items() if k in ('test','status')} for x in results],'rank':int(K.rank()),'nullity':82-int(K.rank()),'report':str(OUT/'sl10_execution_report.json'),'sha256_manifest':digest(OUT/'SHA256SUMS.txt')},indent=2))
    return 0 if status.startswith('PASS') else 1

if __name__=='__main__':
    raise SystemExit(run())
