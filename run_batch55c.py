import sympy as sp, itertools, importlib.util, json, os
from pathlib import Path
p1,p2,p3,p4=sp.symbols('p1 p2 p3 p4')
ps=[p1,p2,p3,p4]
z=[sp.Integer(1),*ps]
# Complete monomial basis in four variables of total degree <=3
mons=[]
for d in range(4):
    mons += [sp.prod(ps[i]**e[i] for i in range(4)) for e in itertools.product(range(d+1), repeat=4) if sum(e)==d]
# unique ordered basis: degree-by-degree product iteration above
mons=list(dict.fromkeys(mons))
assert len(mons)==35, len(mons)
# symmetric Gram matrix variables: independent upper-triangle entries
blocks=[]; allvars=[]; blockvars=[]
for bi in range(4):
    M=sp.zeros(5)
    vv=[]
    for i in range(5):
        for j in range(i,5):
            v=sp.symbols(f'G{bi}_{i}{j}')
            M[i,j]=v; M[j,i]=v
            vv.append(v); allvars.append(v)
    blocks.append(M); blockvars.append(vv)
hvars=sp.symbols('h0:5'); allvars.extend(hvars)
# z^T G z
sos=[(sp.Matrix(z).T*G*sp.Matrix(z))[0] for G in blocks]
h=hvars[0]+sum(hvars[i+1]*ps[i] for i in range(4))
module=sum(ps[i]*sos[i] for i in range(4))+h*(1-sum(ps))
# coefficient matrix for target - module = 0, with target moved RHS
coef_expr=sp.Poly(sp.expand(module),*ps)
rows=[]; rhs=[]
for m in mons:
    rows.append([coef_expr.coeff_monomial(m).coeff(v) if False else sp.diff(coef_expr.coeff_monomial(m),v) for v in allvars])
    rhs.append(sp.expand(coef_expr.coeff_monomial(m)).subs({v:0 for v in allvars}))
A=sp.Matrix(rows)
targets={'D_plus':(p2+p4)/2-p2*p4,'D_minus':p2*p4}
out=Path('/tmp/batch55c_execution'); out.mkdir(exist_ok=True)
report=[]
for name,target in targets.items():
    tp=sp.Poly(sp.expand(target),*ps)
    b=sp.Matrix([tp.coeff_monomial(m)-rhs[i] for i,m in enumerate(mons)])
    aug=A.row_join(b)
    rankA=A.rank(); rankAug=aug.rank()
    consistent=rankA==rankAug
    # Export exact matrices and ordered variable list
    (out/f'{name}_A.txt').write_text('\n'.join(','.join(str(A[i,j]) for j in range(A.cols)) for i in range(A.rows))+'\n')
    (out/f'{name}_b.txt').write_text('\n'.join(str(x) for x in b)+'\n')
    (out/f'{name}_variables.txt').write_text('\n'.join(map(str,allvars))+'\n')
    # exact polynomial nonnegativity identities on simplex, with nonnegative factors
    if name=='D_plus':
        # D+ = 1/2*p2*(1-p4) + 1/2*p4*(1-p2), and 1-p_i=sum of other simplex coordinates
        identity=sp.expand(target-(sp.Rational(1,2)*p2*(1-p4)+sp.Rational(1,2)*p4*(1-p2)))
    else: identity=sp.expand(target-p2*p4)
    report.append({'target':name,'monomials_degree_le_3':len(mons),'unknowns':len(allvars),'equations':len(mons),'rank_A':rankA,'rank_augmented':rankAug,'linear_system_consistent':consistent,'identity_check':str(identity),'identity_zero':identity==0})
# solver availability
mods={m: bool(importlib.util.find_spec(m)) for m in ['cvxpy','clarabel','scs','cvxopt','mosek','sympy','scipy']}
summary={'targets':report,'solver_modules':mods,'export_dir':str(out),'gram_blocks':4,'gram_shape':'5x5 symmetric','gram_independent_variables_per_block':15,'affine_equality_multiplier_coefficients':5,'psd_cone_constraints':4,'certificate_status':'NOT PRODUCED: no SDP solver installed in this execution environment'}
(out/'execution_report.json').write_text(json.dumps(summary,indent=2))
print(json.dumps(summary,indent=2))
