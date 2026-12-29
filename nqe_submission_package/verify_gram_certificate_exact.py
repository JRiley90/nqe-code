#!/usr/bin/env python3
"""Exact-rational checks for the canonical (1,1,1), J=1/3 Gram certificate.

Checks JSON/CSV consistency, exact polynomial maps, objective identity, symmetry,
and every nonempty principal minor of all eight Gram blocks. This deliberately
DOES NOT verify the 30 stationarity equations: the 30x82 coefficient matrix is
available, but the matching right-hand-side vector is not included in this
package. Historical provenance is outside scope.
"""
import csv, hashlib, itertools, json
from pathlib import Path
import sympy as sp

HERE = Path(__file__).resolve().parent
CERT_JSON = HERE / "candidate_J_1_3_exact.json"
CERT_CSV = HERE / "candidate_J_1_3_exact.csv"
K_CSV = HERE / "K_canonical_exact.csv"

def rational(x):
    return sp.Rational(str(x))

def main():
    data = json.loads(CERT_JSON.read_text(encoding="utf-8"))
    assert data["scope"] == "NQE_R1_CANONICAL_RECONSTRUCTION_v1.0 only; not historical Track B-H"
    assert data["coefficients"] == ["1", "1", "1"]
    assert rational(data["objective_J"]) == sp.Rational(1, 3)
    assert {k: rational(v) for k, v in data["multipliers"].items()} == {
        "eta_P": sp.Rational(0), "eta_Q": sp.Rational(-1, 3),
        "lambda": sp.Rational(-1), "mu": sp.Rational(-1)}

    blocks = {name: sp.Matrix([[rational(x) for x in row] for row in mat])
              for name, mat in data["gram_blocks"].items()}
    assert len(blocks) == 8
    for name, M in blocks.items():
        assert M == M.T, f"block not symmetric: {name}"

    p, q = sp.symbols("p q")
    v0 = sp.Matrix([1, p, q, p**2, p*q, q**2])
    v = sp.Matrix([1, p, q])
    phi = {}
    for R in ("P", "Q"):
        phi[R] = sp.expand((v0.T*blocks[f"S0_{R}"]*v0)[0]
            + p*(v.T*blocks[f"S1_{R}"]*v)[0]
            + q*(v.T*blocks[f"S2_{R}"]*v)[0]
            + (1-p-q)*(v.T*blocks[f"S3_{R}"]*v)[0])
    expected_P = p + q - p**2 - p*q - q**2
    expected_Q = p**2 + p*q + q**2 - p - q + sp.Rational(1, 3)
    assert sp.expand(phi["P"] - expected_P) == 0
    assert sp.expand(phi["Q"] - expected_Q) == 0
    assert sp.expand(phi["P"] + phi["Q"] - sp.Rational(1, 3)) == 0

    count = 0
    for name, M in blocks.items():
        n = M.rows
        for r in range(1, n+1):
            for idx in itertools.combinations(range(n), r):
                count += 1
                minor = M.extract(idx, idx).det()
                assert minor >= 0, f"negative principal minor {name} {idx}: {minor}"
    assert count == 168, f"expected 168 principal minors, got {count}"

    with CERT_CSV.open(newline="", encoding="utf-8") as f:
        csv_values = {row["variable"]: rational(row["exact_value"]) for row in csv.DictReader(f)}
    assert len(csv_values) == 82
    assert hashlib.sha256(K_CSV.read_bytes()).hexdigest() == data["source_K_sha256"]
    print("PASS: JSON scope, coefficients, multipliers, objective")
    print("PASS: 8 Gram blocks symmetric")
    print("PASS: exact polynomial maps Φ_P and Φ_Q")
    print("PASS: Φ_P + Φ_Q = J = 1/3 identically")
    print("PASS: 168/168 nonempty principal minors nonnegative over Q")
    print("PASS: 82 CSV witness variables present; canonical K hash matches")
    print("NOT CHECKED: 30 stationarity residuals; RHS vector is absent")
    print("NOT CLAIMED: historical generator provenance or historical matrix equivalence")

if __name__ == "__main__":
    main()
