#!/usr/bin/env python3
"""Exact symbolic obstruction to objective-zero feasibility in canonical Track B-C.

Scope: declared NQE_R1_CANONICAL_RECONSTRUCTION_v1.0 only. No historical chart,
RREF, or historical coefficient mapping is used.
"""
from pathlib import Path
import json, hashlib
import sympy as sp

OUT = Path(__file__).resolve().parent
p, q = sp.symbols('p q', real=True)
alpha, beta, gamma = sp.symbols('alpha beta gamma', real=True)
f = alpha*p**2 + beta*p*q + gamma*q**2

# The canonical stationarity polynomial identities are:
# Phi_P + eta_P + lambda*p + mu*q = -f
# Phi_Q + eta_Q - lambda*p - mu*q = +f
# Summing yields J = -eta_P-eta_Q = Phi_P+Phi_Q.
# For PSD Gram blocks and simplex localizers, Phi_P,Phi_Q >= 0 on the simplex.
# If J=0, both Phi terms vanish on the open simplex interior. Then the first
# identity implies f is affine there. Since the interior is open in R^2,
# polynomial identity forces all quadratic coefficients to vanish.
hessian = sp.hessian(f, (p, q))
assert hessian == sp.Matrix([[2*alpha, beta], [beta, 2*gamma]])
coeff_conditions = [sp.Eq(hessian[0,0], 0), sp.Eq(hessian[0,1], 0), sp.Eq(hessian[1,1], 0)]
assert [sp.solve(coeff_conditions, [alpha,beta,gamma])] == [{alpha:0,beta:0,gamma:0}]

# Exact test-fixture specialization already used by the canonical feasibility run.
fixture = {alpha: sp.Rational(2), beta: sp.Rational(-3), gamma: sp.Rational(5)}
fixture_hessian = hessian.subs(fixture)
assert fixture_hessian == sp.Matrix([[4,-3],[-3,10]])
assert fixture_hessian != sp.zeros(2,2)

result = {
  'title': 'Exact symbolic obstruction to objective-zero canonical feasibility',
  'scope': 'NQE_R1_CANONICAL_RECONSTRUCTION_v1.0 only; no historical mapping asserted',
  'status': 'PROVED_CONDITIONAL_ON_DECLARED_CANONICAL_IDENTITIES',
  'objective': 'J = -eta_P - eta_Q = Phi_P + Phi_Q',
  'polynomial_target': 'f(p,q) = alpha*p^2 + beta*p*q + gamma*q^2',
  'assumptions': [
    'All eight Gram matrices are positive semidefinite.',
    'Localizers are p, q, and 1-p-q on the simplex.',
    'Canonical stationarity identities are Phi_P + eta_P + lambda*p + mu*q = -f and Phi_Q + eta_Q - lambda*p - mu*q = +f.',
    'The coefficient triple (alpha,beta,gamma) is fixed.'
  ],
  'exact_hessian': [[str(hessian[i,j]) for j in range(2)] for i in range(2)],
  'zero_objective_implication': 'J=0 forces Phi_P=Phi_Q=0 on the open simplex interior; the first identity then forces f to be affine on an open subset of R^2.',
  'necessary_and_sufficient_coefficient_condition_for_zero_objective_not_to_be_ruled_out': 'alpha=beta=gamma=0',
  'theorem': 'A feasible point with J=0 exists if and only if alpha=beta=gamma=0. If the triple is nonzero, no feasible point attains J=0; if the triple is zero, the all-zero Gram/multiplier vector is feasible with J=0.',
  'test_fixture': {'alpha':'2','beta':'-3','gamma':'5','hessian':[[str(fixture_hessian[i,j]) for j in range(2)] for i in range(2)],'zero_objective_feasible':'NO'},
  'important_limit': 'Nonattainment of zero does NOT prove infimum J is strictly positive. A sequence of feasible points could have J tending to zero without attaining it; the infimum remains OPEN.',
  'historical_track': 'Track B-H remains PAUSED / FROZEN; no 32-dimensional chart used.'
}
json_path = OUT/'zero_objective_obstruction_exact.json'
md_path = OUT/'zero_objective_obstruction_exact.md'
json_path.write_text(json.dumps(result, indent=2)+'\n', encoding='utf-8')
md_path = OUT/'zero_objective_obstruction_exact.md'

def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
print(json.dumps({'result':'PASS','symbolic_hessian':str(hessian),'generic_zero_objective_requires':{'alpha':'0','beta':'0','gamma':'0'},'fixture':'(2,-3,5)','fixture_zero_objective_feasible':False,'json_sha256':sha(json_path)}, indent=2))
