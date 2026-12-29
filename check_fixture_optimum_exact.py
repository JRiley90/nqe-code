#!/usr/bin/env python3
"""Exact rational proof that the canonical fixture optimum is 5/2.

Scope: declared canonical formulation NQE_R1_CANONICAL_RECONSTRUCTION_v1.0,
fixture (alpha,beta,gamma)=(2,-3,5). This does not concern historical Track B-H.
"""
from fractions import Fraction as F
import json, hashlib, subprocess, sys
from pathlib import Path
import sympy as sp

OUT = Path(__file__).resolve().parent
FEAS = OUT / 'canonical_feasible_point_exact.json'
SCRIPT = OUT / 'construct_canonical_feasible_point.py'

# Exact algebraic identity D = 2 f + a p + b q + c.
p, q, a, b, c, J = sp.symbols('p q a b c J', real=True)
alpha, beta, gamma = map(sp.Rational, (2, -3, 5))
f = alpha*p**2 + beta*p*q + gamma*q**2
D = sp.expand(2*f + a*p + b*q + c)
assert sp.expand(D - (4*p**2 - 6*p*q + 10*q**2 + a*p + b*q + c)) == 0

# Feasibility implies |D| <= J at every simplex point, since
# Phi_P=(J-D)/2 >= 0 and Phi_Q=(J+D)/2 >= 0.
D01 = sp.expand(D.subs({p:0,q:1}))       # 10+b+c
D10 = sp.expand(D.subs({p:1,q:0}))       # 4+a+c
Dhalf = sp.expand(D.subs({p:sp.Rational(1,2),q:sp.Rational(1,2)})) # 2+a/2+b/2+c
assert sp.expand(D01 - (10+b+c)) == 0
assert sp.expand(D10 - (4+a+c)) == 0
assert sp.expand(Dhalf - (2+a/2+b/2+c)) == 0

# Selected point inequalities:
# D(0,1) <= J gives b+c <= J-10.
# D(1,0) <= J gives a+c <= J-4.
# D(1/2,1/2) >= -J gives a+b+2c >= -2J-4.
# Last two imply b+c >= -3J. Together, 4J >= 10.
assert sp.expand(((-2*J-4) - (J-4)) - (-3*J)) == 0
assert sp.expand((J-10) - (-3*J) - (4*J-10)) == 0

# The existing rational witness is independently generated/verified by its
# exact stationarity and all-principal-minor checker.
run = subprocess.run([sys.executable, str(SCRIPT)], check=True, capture_output=True, text=True)
report = json.loads(FEAS.read_text())
assert report['stationarity']['result'] == 'PASS'
assert report['stationarity']['exact_zero_residual_rows'] == 30
assert report['psd']['result'] == 'PASS'
assert report['psd']['total_principal_minors_checked'] == 168
assert report['psd']['negative_principal_minors'] == 0
assert report['test_objective_coefficients']['kappa_A_H'] == '2'
assert report['test_objective_coefficients']['kappa_B_H'] == '-3'
assert report['test_objective_coefficients']['kappa_C_H'] == '5'
assert F(report['objective_value_minus_etaP_minus_etaQ']) == F(5,2)

proof = {
  'title': 'Exact canonical fixture optimum certificate',
  'scope': 'NQE_R1_CANONICAL_RECONSTRUCTION_v1.0 only; not historical Track B-H',
  'fixture': {'alpha':'2','beta':'-3','gamma':'5','classification':'declared rational test fixture'},
  'lower_bound': {
    'identity': 'D=Phi_Q-Phi_P=2f+a*p+b*q+c',
    'nonnegativity_consequence': '|D|<=J at every simplex point',
    'evaluations': {
      '(0,1)': 'D=10+b+c; D<=J implies b+c<=J-10',
      '(1,0)': 'D=4+a+c; D<=J implies a+c<=J-4',
      '(1/2,1/2)': 'D=2+a/2+b/2+c; D>=-J implies a+b+2c>=-2J-4'
    },
    'elimination': 'The last two inequalities imply b+c>=-3J. Combining with b+c<=J-10 gives 4J>=10.',
    'exact_result': 'J>=5/2'
  },
  'upper_bound_witness': {
    'objective': '5/2',
    'stationarity_rows': 30,
    'exact_zero_residual_rows': 30,
    'principal_minors_checked': 168,
    'negative_principal_minors': 0,
    'result': 'PASS; witness and exact PSD checks supplied by construct_canonical_feasible_point.py'
  },
  'conclusion': {'infimum':'5/2','attained':True,'status':'PROVED for this canonical rational fixture'},
  'limitations': [
    'This proves the optimum only for the declared canonical fixture (2,-3,5).',
    'It does not identify the historical coefficients or resolve R0/R1/R2/R3.',
    'It does not authorize historical chart reduction or gate promotion.'
  ]
}
path = OUT / 'fixture_optimum_exact.json'
path.write_text(json.dumps(proof, indent=2)+'\n')
md = r'''# Exact canonical fixture optimum certificate

**Scope:** `NQE_R1_CANONICAL_RECONSTRUCTION_v1.0` only; fixture \((\alpha,\beta,\gamma)=(2,-3,5)\). Not a historical Track B-H result.

Let \(D=\Phi_Q-\Phi_P=2f+ap+bq+c\), so for this fixture
\[
D(p,q)=4p^2-6pq+10q^2+ap+bq+c.
\]
Since \(J=\Phi_P+\Phi_Q\) and both module polynomials are nonnegative on the simplex, \(|D|\leq J\) there.

Evaluate at three simplex points:
- \((0,1)\): \(10+b+c\leq J\), hence \(b+c\leq J-10\).
- \((1,0)\): \(4+a+c\leq J\), hence \(a+c\leq J-4\).
- \((1/2,1/2)\): \(2+a/2+b/2+c\geq-J\), hence \(a+b+2c\geq-2J-4\).

The last two inequalities imply \(b+c\geq-3J\). Combining this with \(b+c\leq J-10\) gives \(4J\geq10\), so
\[
\boxed{J\geq\frac52}.
\]

The existing rational witness for this fixture has \(J=5/2\), satisfies all 30 stationarity equations with exact zero residual, and passes all 168 exact principal-minor checks. Therefore
\[
\boxed{\inf J=\frac52,\quad\text{and the infimum is attained}.}
\]

**Status:** PROVED for this canonical fixture. This does not authenticate historical coefficients, resolve R0/R1/R2/R3, or authorize any historical chart reduction.
'''
mdpath = OUT / 'fixture_optimum_exact.md'
mdpath.write_text(md)

def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
summary = {
  'lower_bound_algebra': 'PASS',
  'feasible_witness_stationarity': 'PASS (30/30 exact zero residuals)',
  'feasible_witness_psd': 'PASS (168 principal minors; zero negative)',
  'lower_bound': '5/2', 'witness_objective': '5/2',
  'optimum': '5/2', 'attainment': True,
  'proof_json_sha256': sha(path), 'proof_markdown_sha256': sha(mdpath),
  'scope': 'canonical fixture only; historical gates unchanged'
}
print(json.dumps(summary, indent=2))
