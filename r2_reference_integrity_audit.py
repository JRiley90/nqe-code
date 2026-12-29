#!/usr/bin/env python3
"""Fail-closed Stage 3A.7 R2 reference-integrity audit.

This program parses the recovered archived RREF export and checks its internal
exact-rational structure. It deliberately does NOT claim entrywise R2 equality
against an independently reconstructed unreduced K or RHS: those comparison
inputs were not found among the recovered artifacts. The RREF is never used to
construct a purported independent matrix.
"""
from pathlib import Path
from fractions import Fraction
import hashlib, json, platform, re, sys
import sympy as sp

ROOT = Path(__file__).resolve().parent
REF = ROOT / 'stage3a7_rational_reduction.txt'
text = REF.read_text(encoding='utf-8')
sha256 = hashlib.sha256(REF.read_bytes()).hexdigest()

# Parse the declared pivot/free columns.
def parse_declared_list(label):
    m = re.search(rf'{re.escape(label)} \(0-based\): ([^\n]+)', text)
    if not m: raise ValueError(f'Missing declaration: {label}')
    return [int(x.strip()) for x in m.group(1).split(',') if x.strip()]

declared_pivots = parse_declared_list('Pivot columns')
declared_free = parse_declared_list('Free columns')

# Parse variable mapping and ensure exactly x[0]..x[81] with no gaps/duplicates.
var_section = text.split('Variable order:', 1)[1].split('RREF of augmented matrix', 1)[0]
var_pairs = [(int(i), name.strip()) for i, name in re.findall(r'x\[(\d+)\] = ([^\n]+)', var_section)]
var_indices = [i for i, _ in var_pairs]

# Parse sparse RREF rows; columns 0..81 are coefficients and column 82 is RHS.
row_section = text.split('RREF of augmented matrix [K|-c]', 1)[1].split('\nConsistency:', 1)[0]
row_lines = re.findall(r'^row (\d+): (.*)$', row_section, flags=re.M)
rows = []
row_pivots = []
parse_errors = []
for expected_row, (rownum_s, body) in enumerate(row_lines, start=1):
    rownum = int(rownum_s)
    if rownum != expected_row:
        parse_errors.append(f'row numbering gap/duplicate: expected {expected_row}, got {rownum}')
    vec = [sp.Rational(0) for _ in range(83)]
    seen_cols = set()
    for term in body.split('|'):
        term = term.strip()
        m = re.fullmatch(r'(\d+):(.+)', term)
        if not m:
            parse_errors.append(f'row {rownum}: malformed term {term!r}')
            continue
        col = int(m.group(1)); value_text = m.group(2).strip()
        if not 0 <= col <= 82:
            parse_errors.append(f'row {rownum}: out-of-range column {col}')
            continue
        if col in seen_cols:
            parse_errors.append(f'row {rownum}: duplicate column {col}')
            continue
        seen_cols.add(col)
        # Values in the archive are exact rationals or linear symbolic A/B/C terms.
        expr = sp.sympify(value_text, locals={'A':sp.Symbol('A'), 'B':sp.Symbol('B'), 'C':sp.Symbol('C')}, rational=True)
        vec[col] = expr
    rows.append(vec)
    nonzero_coeffs = [j for j in range(82) if vec[j] != 0]
    row_pivots.append(nonzero_coeffs[0] if nonzero_coeffs else None)

if len(rows) != 30:
    parse_errors.append(f'expected 30 RREF rows, found {len(rows)}')

M = sp.Matrix([[row[j] for j in range(82)] for row in rows]) if rows else sp.zeros(0,82)
aug = sp.Matrix(rows) if rows else sp.zeros(0,83)
actual_pivots = row_pivots
actual_free = [j for j in range(82) if j not in actual_pivots]

# RREF structural checks: pivot columns form identity, each pivot row has leading 1,
# and all nonzero terms in other pivot columns are zero.
structural_errors = []
for i, p in enumerate(actual_pivots):
    if p is None: continue
    if M[i,p] != 1:
        structural_errors.append(f'row {i+1}, pivot col {p}: value is {M[i,p]}, not 1')
    for k, q in enumerate(actual_pivots):
        expected = sp.Integer(1) if i == k else sp.Integer(0)
        if M[i,q] != expected:
            structural_errors.append(f'pivot submatrix mismatch at row {i+1}, col {q}: {M[i,q]} != {expected}')
# All RHS terms should be exactly 0 or +/- A/2, +/- B/2, +/- C/2.
A,B,C = sp.symbols('A B C')
allowed_rhs = {sp.Integer(0), -A/2, A/2, -B/2, B/2, -C/2, C/2}
rhs = [row[82] for row in rows]
rhs_errors = [f'row {i+1}: unexpected RHS term {v}' for i,v in enumerate(rhs) if v not in allowed_rhs]

rank = M.rank() if M.rows else 0
rank_aug_generic = aug.rank() if aug.rows else 0

conditions = [
 {'id':'C1','condition':'Dimensions and reference integrity','status':'PASS' if len(rows)==30 and M.shape==(30,82) and len(var_pairs)==82 and sorted(var_indices)==list(range(82)) and not parse_errors else 'FAIL',
  'evidence':f'parsed {len(rows)} rows; coefficient matrix shape {M.shape}; {len(var_pairs)} variable mappings; parse errors={len(parse_errors)}'},
 {'id':'C2','condition':'Entrywise exact coefficient-matrix comparison','status':'FAIL',
  'evidence':'No independent unreduced 30x82 reconstructed K export/harness input was present among the recovered artifacts. The archived file supplies the reduced RREF, not raw K. No cross-source coefficient equality claim is made.'},
 {'id':'C3','condition':'Entrywise exact symbolic RHS comparison','status':'FAIL',
  'evidence':'No independently generated symbolic RHS vector aligned to the unreduced K was recovered. The archived RREF RHS was parsed exactly and checked internally only.'},
 {'id':'C4','condition':'Pivot/rank reconciliation','status':'PASS' if actual_pivots==declared_pivots and actual_free==declared_free and rank==30 and rank_aug_generic==30 and not structural_errors else 'FAIL',
  'evidence':f'actual pivots match declaration={actual_pivots==declared_pivots}; free columns match={actual_free==declared_free}; rank(M)={rank}; rank([M|rhs])={rank_aug_generic}; structural errors={len(structural_errors)}'},
 {'id':'C5','condition':'Mismatch diagnostics and exact parsing','status':'PASS' if not parse_errors and not structural_errors and not rhs_errors else 'FAIL',
  'evidence':f'parse errors={len(parse_errors)}; RREF structural errors={len(structural_errors)}; RHS-form errors={len(rhs_errors)}. Cross-source entrywise mismatch count is UNCOMPUTABLE because the independent matrix/RHS are absent.'},
 {'id':'C6','condition':'Explicit fail-closed R2 gate disposition','status':'FAIL',
  'evidence':'R2 NOT PASSED. C2 and C3 fail because the required independent matrix and RHS comparison inputs are unavailable. This is an evidence/input failure, not a finding that any particular mathematical coefficient is wrong.'}
]

report = {
 'title':'Stage 3A.7 R2 Reference-Integrity Audit (Fail-Closed Partial Execution)',
 'execution_status':'PARTIAL EXECUTION; FULL R2 NOT PASSED',
 'reference_file':REF.name,
 'reference_sha256':sha256,
 'reference_bytes':REF.stat().st_size,
 'python_version':platform.python_version(),
 'sympy_version':sp.__version__,
 'arithmetic':'exact SymPy rationals and symbolic A,B,C; no floating-point arithmetic',
 'parsed':{'row_count':len(rows),'coefficient_shape':list(M.shape),'augmented_shape':list(aug.shape),'variable_mapping_count':len(var_pairs),'variable_indices_complete':sorted(var_indices)==list(range(82)),'pivot_columns_declared':declared_pivots,'pivot_columns_parsed':actual_pivots,'free_columns_declared':declared_free,'free_columns_parsed':actual_free,'coefficient_rank':rank,'augmented_rank_generic':rank_aug_generic,'rhs_terms':[str(v) for v in rhs]},
 'diagnostics':{'parse_errors':parse_errors,'structural_errors':structural_errors,'rhs_form_errors':rhs_errors,'entrywise_matrix_mismatch_count':'UNCOMPUTABLE: independent unreduced K unavailable','entrywise_rhs_mismatch_count':'UNCOMPUTABLE: independent unreduced RHS unavailable'},
 'conditions':conditions,
 'gate_decision':'R2 REMAINS PARTIAL / PENDING; DO NOT UNPAUSE TRACK B',
 'scope_limit':'This verifies internal consistency of the recovered RREF artifact. It does not compare independently reconstructed unreduced K and -c against the original pre-RREF generator/export, does not recover R0 provenance, and does not authorize Track B.'
}
(ROOT/'r2_execution_report.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
with (ROOT/'r2_execution_report.txt').open('w',encoding='utf-8') as f:
    f.write(report['title']+'\n')
    f.write('='*len(report['title'])+'\n\n')
    f.write(f"Status: {report['execution_status']}\nReference SHA-256: {sha256}\nReference bytes: {REF.stat().st_size}\nPython: {platform.python_version()}\nSymPy: {sp.__version__}\nArithmetic: exact rational/symbolic; no floating point\n\n")
    f.write('Reference checks\n')
    f.write(f"- Parsed rows: {len(rows)} (expected 30)\n- Coefficient shape: {M.shape} (expected 30x82)\n- Augmented shape: {aug.shape} (expected 30x83)\n- Variable mappings: {len(var_pairs)} (expected 82)\n- Rank: {rank}; augmented generic rank: {rank_aug_generic}\n- Pivot list exact match: {actual_pivots==declared_pivots}\n- Free list exact match: {actual_free==declared_free}\n- Parse errors: {len(parse_errors)}; RREF structural errors: {len(structural_errors)}; RHS-form errors: {len(rhs_errors)}\n\n")
    f.write('Six reconciliation conditions\n')
    for c in conditions:
        f.write(f"{c['id']} [{c['status']}] {c['condition']}\n  {c['evidence']}\n")
    f.write('\nGate disposition: R2 REMAINS PARTIAL / PENDING; DO NOT UNPAUSE TRACK B.\n')
    f.write('Important: C2/C3 are FAIL due to unavailable independent comparison inputs, not because a specific coefficient mismatch was found.\n')
    f.write('\nRaw diagnostics\n')
    for key in ('parse_errors','structural_errors','rhs_form_errors'):
        f.write(f'{key}: {json.dumps(report["diagnostics"][key])}\n')
print(json.dumps(report,indent=2))
