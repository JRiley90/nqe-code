#!/usr/bin/env python3
"""Exact-rational RREF comparison at H*=(-1,-1,1), kappa=1.

Compares the augmented RREF of the SL-10 canonical K|-c after substituting
A_H=-1, B_H=-1, C_H=1 with the sparse archived Stage 3A.7 RREF text.
This is an RREF-level structural comparison, NOT an unreduced entrywise R2 audit.
"""
from pathlib import Path
import hashlib, json, re, sys
import sympy as sp

if len(sys.argv) != 3:
    raise SystemExit(f"usage: {sys.argv[0]} <K_raw_canonical.txt> <stage3a7_rational_reduction.txt>")
k_path, ref_path = map(Path, sys.argv[1:])
base = k_path.parent
rhs_path = base / "rhs_raw_canonical.txt"
ns = {"Matrix": sp.Matrix, "A_H": sp.Symbol("A_H"), "B_H": sp.Symbol("B_H"), "C_H": sp.Symbol("C_H")}
K = sp.Matrix(eval(k_path.read_text(), ns))
rhs = sp.Matrix(eval(rhs_path.read_text(), ns))
subs = {sp.Symbol("A_H"): -1, sp.Symbol("B_H"): -1, sp.Symbol("C_H"): 1}
K, rhs = K.subs(subs), rhs.subs(subs)
if K.shape != (30, 82) or rhs.shape != (30, 1):
    raise SystemExit(f"unexpected shape K={K.shape}, rhs={rhs.shape}")
actual, pivots = (K.row_join(rhs)).rref()
text = ref_path.read_text()
try:
    section = text.split("RREF of augmented matrix [K|-c]")[1].split("Consistency:")[0]
except IndexError:
    raise SystemExit("reference RREF section not found")
rows = re.findall(r"row \d+:.*", section)
if len(rows) != 30:
    raise SystemExit(f"expected 30 sparse RREF rows, found {len(rows)}")
expected = sp.zeros(30, 83)
for i, line in enumerate(rows):
    parts = line.split("|")
    for col, val in re.findall(r"(\d+):([^\s|]+)", parts[0]):
        expected[i, int(col)] = sp.sympify(val)
    for part in parts[1:]:
        for col, val in re.findall(r"(\d+):([^\s|]+)", part):
            expected[i, int(col)] = sp.sympify(val, locals={"A": sp.Integer(-1), "B": sp.Integer(-1), "C": sp.Integer(1)})
cell_mismatches = []
for i in range(30):
    for j in range(83):
        delta = sp.simplify(actual[i, j] - expected[i, j])
        if delta != 0:
            cell_mismatches.append({"row_1based": i+1, "column_0based_augmented": j,
                                    "computed": str(actual[i,j]), "reference": str(expected[i,j]), "difference": str(delta)})
ref_pivots = tuple(next((j for j in range(83) if expected[i,j] != 0), None) for i in range(30))
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
report = {
  "record_id": "RREF-COMPARE-HSTAR-001",
  "classification": "exact-rational execution evidence; RREF-level comparison only",
  "scope": {"H_star": {"A": -1, "B": -1, "C": 1}, "kappa": 1, "matrix": "augmented [K|-c] RREF", "computed_shape": [30,83]},
  "inputs": {"K_raw_canonical.txt": {"path": str(k_path), "sha256": sha(k_path)},
             "rhs_raw_canonical.txt": {"path": str(rhs_path), "sha256": sha(rhs_path)},
             "stage3a7_rational_reduction.txt": {"path": str(ref_path), "sha256": sha(ref_path)}},
  "result": {"computed_rank": len(pivots), "computed_pivot_columns_0based": list(pivots),
             "reference_pivot_columns_0based": list(ref_pivots), "reference_rows_parsed": len(rows),
             "cells_compared": 30*83, "cell_mismatch_count": len(cell_mismatches),
             "first_mismatches": cell_mismatches[:20], "exact_rref_match": len(cell_mismatches)==0},
  "interpretation": "Exact match of the canonical augmented RREF at H* to the archived sparse RREF text. This does not establish entrywise equality of unreduced K/RHS, authenticate historical provenance, verify the reported Gram blocks, or certify PSD/minors.",
  "gate_disposition": {"R0": "BLOCKED", "R1": "PARTIAL", "R2": "NOT PASSED", "R3": "OPEN / UNVERIFIED", "Track B": "PAUSED / candidate pending independent certificate rerun", "gate_promotion": "NONE"}
}
out = Path("rref_compare_stage3a7_Hstar_report.json")
out.write_text(json.dumps(report, indent=2) + "\n")
print(json.dumps(report, indent=2))
print(f"report_written={out.resolve()}")
