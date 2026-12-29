#!/usr/bin/env python3
"""Exact check of a candidate recession direction in the canonical 30x82 system.

Scope: canonical v1.0 only. This is not a mapping of historical reduced-chart
coordinates k14/k29 to canonical coordinates and is not a feasibility certificate.
"""
import csv, json, hashlib
from fractions import Fraction
from pathlib import Path

ROOT = Path('/mnt/data/NQE_R1_CANONICAL_RECONSTRUCTION_v1.0')
K_PATH = ROOT / 'results' / 'K_canonical_exact.csv'
OUT = Path('/mnt/data/NQE_TrackB_C_Recession_Direction')

with K_PATH.open(newline='') as f:
    reader = csv.reader(f)
    headers = next(reader)
    rows = [[Fraction(v) for v in row] for row in reader]
assert len(rows) == 30 and all(len(r) == 82 for r in rows)
assert len(headers) == 82

# d adds t to each S0_P[1,1] / S0_Q[1,1] and subtracts t from eta_P / eta_Q.
# Under the canonical stationarity equations, each change cancels in its y00 row.
d = [Fraction(0) for _ in range(82)]
indices = {name: i for i, name in enumerate(headers)}
for name, value in [('S0_P[1,1]', 1), ('eta_P', -1), ('S0_Q[1,1]', 1), ('eta_Q', -1)]:
    d[indices[name]] = Fraction(value)

Kd = [sum(row[j] * d[j] for j in range(82)) for row in rows]
zero_rows = [i for i, val in enumerate(Kd) if val == 0]
assert len(zero_rows) == 30, Kd

# Canonical dual objective is min(-eta_P - eta_Q), hence its directional derivative is +2.
obj_grad = [Fraction(0) for _ in range(82)]
obj_grad[indices['eta_P']] = Fraction(-1)
obj_grad[indices['eta_Q']] = Fraction(-1)
dobj = sum(obj_grad[j] * d[j] for j in range(82))
assert dobj == 2

# Under the opposite sign convention min(eta_P + eta_Q), derivative is -2.
alt_dobj = -dobj
assert alt_dobj == -2

# Principal-minor counts: 6x6 has 2^6-1=63 nonempty principal minors;
# each 3x3 has 2^3-1=7. Two S0 and six localizers => 2*63+6*7=168.
minor_count = 2 * (2**6 - 1) + 6 * (2**3 - 1)
assert minor_count == 168

report = {
  'title': 'Canonical recession-direction exact check',
  'scope': 'NQE_R1_CANONICAL_RECONSTRUCTION_v1.0 only',
  'source_matrix': str(K_PATH),
  'matrix_dimensions': [len(rows), len(headers)],
  'direction_nonzero_components': {k: str(d[v]) for k, v in indices.items() if d[v] != 0},
  'exact_stationarity_check': {'rows_checked': 30, 'zero_residual_rows': len(zero_rows), 'Kd': [str(v) for v in Kd], 'result': 'PASS'},
  'PSD_recession_argument': {
    'S0_P_direction': 'diag(1,0,0,0,0,0) is PSD',
    'S0_Q_direction': 'diag(1,0,0,0,0,0) is PSD',
    'other_Gram_block_directions': 'zero',
    'consequence': 'If a canonical feasible base point exists, adding t>=0 times this direction preserves each PSD block and stationarity.'
  },
  'objective_directional_derivative': {
    'declared_canonical_minimize_minus_etaP_minus_etaQ': str(dobj),
    'interpretation': 'objective increases by 2t; this is not a descent ray for the declared canonical minimization objective',
    'opposite_minimize_plus_etaP_plus_etaQ': str(alt_dobj),
    'interpretation_opposite': 'objective decreases by 2t; sign convention would produce an unbounded descent direction if a feasible base point exists'
  },
  'principal_minor_count': {'formula': '2*(2^6-1)+6*(2^3-1)', 'count': minor_count},
  'limitations': [
    'No feasible base point is supplied or certified by this test.',
    'No mapping from historical reduced-chart coordinates k14/k29 to canonical coordinates is authenticated.',
    'No historical R2 comparison, R3 pruning authorization, or Track B feasibility certificate is produced.'
  ]
}
(OUT / 'canonical_recession_direction_report.json').write_text(json.dumps(report, indent=2) + '\n')

md = '''# Canonical Recession-Direction Check\n\n**Result: exact stationarity-direction check PASS; no feasibility or historical claim.**\n\n## Direction checked\n\nThe 82-coordinate canonical direction is\n\n- `S0_P[1,1] = +1`, `eta_P = -1`;\n- `S0_Q[1,1] = +1`, `eta_Q = -1`;\n- all other components are zero.\n\nExact multiplication by the stored canonical matrix gives `K d = 0` in all 30 rows.\n\n## PSD stability\n\nThe direction adds a nonnegative rank-one PSD matrix to each 6x6 `S0` block and changes no localizer block. Therefore, conditional on an existing feasible base point, adding `t d` for `t >= 0` preserves PSD and stationarity. This is a recession-direction statement, not proof that a feasible base point exists.\n\nThe count of all nonempty principal minors is `2*(2^6-1) + 6*(2^3-1) = 168`. The PSD-preservation argument follows directly from cone closure and does not require pretending to have checked 168 parameterized determinant polynomials individually.\n\n## Objective-sign finding\n\nFor the canonical dual objective **minimize `-eta_P - eta_Q`**, the directional derivative is `+2`, so this direction raises the objective by `2t`; it is **not** a descent ray for that minimization problem. For the opposite objective `minimize `eta_P + eta_Q``, the derivative is `-2`, giving a descent direction if a feasible base point exists.\n\nThus the historical reduced-chart statement that `k14+k29 -> -infinity` cannot be transferred to this canonical formulation unless the mapping and sign convention relating `k14,k29` to `eta_P,eta_Q` are explicitly derived. The available material does not establish that mapping.\n\n## Governance boundary\n\n- Track B-C: algebraic recession direction checked; feasibility remains unproved.\n- Track B-H: unchanged, PAUSED / FROZEN.\n- R0: BLOCKED. R1: PARTIAL. R2: NOT PASSED. R3: OPEN / UNVERIFIED.\n- No gate promotion.\n'''
(OUT / 'canonical_recession_direction_report.md').write_text(md)

# Hash the exact outputs and input matrix used.
files = [K_PATH, OUT / 'check_canonical_recession_direction.py', OUT / 'canonical_recession_direction_report.json', OUT / 'canonical_recession_direction_report.md']
with (OUT / 'SHA256SUMS.txt').open('w') as f:
    for p in files:
        digest = hashlib.sha256(p.read_bytes()).hexdigest()
        f.write(f'{digest}  {p}\n')
print(json.dumps({'result':'PASS','matrix_dimensions':[30,82],'Kd_zero_rows':len(zero_rows),'objective_derivative_minimize_minus_eta':str(dobj),'principal_minor_count':minor_count,'report':str(OUT/'canonical_recession_direction_report.md')}, indent=2))
