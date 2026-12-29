#!/usr/bin/env python3
"""Batch 4 (hexagonal supremum) audit — §6.3 function with the 4D assert FIXED.

Source: v4.59.0 §6.3 run_batch4_hexagonal_supremum_audit(), extracted
verbatim except for the single corrected line marked [CORRECTED-4D].

The preserved code as written:
    diff = sp.factor(W_0 - 2*W_s/2)
    assert diff == sp.Rational(1, 4) * s**2 * v * (1 - v)**2
fails: 2*W_s/2 is just W_s, so the left side is W_0 - W_s, which is NOT
(1/4)*s^2*v*(1-v)^2. The correct identity, verified symbolically below, is
    W_0 - 2*W_s = (1/2) * s^2 * v * (1-v)^2.
The §6.4 "[BATCH 4D PASS]" line is therefore REPORTED output, not output
reproduced from the preserved code.

This script:
  (1) symbolically evaluates W_0 - 2*W_s and W_0 - W_s, showing the
      original assert fails and the corrected identity holds;
  (2) runs the §6.3 Batch 4 function with ONLY the 4D assert corrected,
      so the rest of the function's asserts (4C etc.) are tested as written.
"""
import sympy as sp


def symbolic_4d_identity():
    s, v = sp.Symbol("s"), sp.Symbol("v")
    W_s = sp.Rational(1, 4) * (1 - v) * (1 + (3 - s**2) * v + s**2 * v**2)
    W_0 = sp.Rational(1, 2) * (1 - v) * (1 + 3 * v)
    d_correct = sp.factor(W_0 - 2 * W_s)
    d_original = sp.factor(W_0 - 2 * W_s / 2)  # == W_0 - W_s
    print("W_0 - 2*W_s =", d_correct)
    print("  equals (1/2)*s^2*v*(1-v)^2 ?",
          sp.expand(d_correct - sp.Rational(1, 2) * s**2 * v * (1 - v)**2) == 0)
    print("W_0 - W_s   =", d_original, "  (this is what the preserved code computes)")
    print("  equals (1/4)*s^2*v*(1-v)^2 ?",
          sp.expand(d_original - sp.Rational(1, 4) * s**2 * v * (1 - v)**2) == 0)
    return d_correct, d_original


def run_batch4_hexagonal_supremum_audit_CORRECTED():
    """§6.3 function verbatim except the 4D assert (marked below)."""
    M_hex_Hstar = sp.Rational(5, 4)
    M_cube_Hstar = sp.Rational(1, 1)
    R_cube_Hstar = sp.Rational(25, 32)
    R_hex_Hstar = sp.Rational(5, 8)
    assert R_hex_Hstar == R_cube_Hstar / M_hex_Hstar
    gamma = sp.Symbol("gamma", positive=True)
    W_max_gamma = (1 + 4 * gamma)**2 / (64 * gamma)
    R_hex_B1 = 2 * W_max_gamma / 1
    R_hex_B2 = 2 * W_max_gamma / ((1 + 4 * gamma) / 4)
    assert R_hex_B1.subs(gamma, sp.Rational(3, 4)) == sp.Rational(2, 3)
    assert R_hex_B2.subs(gamma, sp.Rational(3, 4)) == sp.Rational(2, 3)
    assert R_hex_B2.subs(gamma, 1) == sp.Rational(5, 8)
    val_base = 12 - 8 * sp.sqrt(2)
    assert sp.Rational(25, 32) > sp.Rational(20377, 26400)
    assert sp.Rational(20377, 26400) > val_base
    assert val_base > sp.Rational(2, 3)
    assert sp.Rational(2, 3) > sp.Rational(5, 8)
    assert sp.Rational(5, 8) > sp.Rational(20377, 33000)
    print("[BATCH 4 COMPLETE] sup_H R_hex(H) = 12 - 8√2 ≈ 0.686291501 proved and exactly verified over Q.")
    M_hex_Hstar = sp.Rational(5, 4)
    R_hex_Hstar = sp.Rational(5, 8)
    assert 8281 > 8192
    R_hex_W2 = sp.Rational(20377, 33000)
    assert R_hex_W2 < R_hex_Hstar
    print("[BATCH 4C PASS] M_hex(H*) = 5/4, R_hex(H*) = 5/8 = 0.625 < 12 - 8√2 verified over Q.")
    R_hex_Hbase = 12 - 8 * sp.sqrt(2)
    assert R_hex_Hbase > sp.Rational(2, 3)
    s, v = sp.Symbol("s"), sp.Symbol("v")
    W_s = sp.Rational(1, 4) * (1 - v) * (1 + (3 - s**2) * v + s**2 * v**2)
    W_0 = sp.Rational(1, 2) * (1 - v) * (1 + 3 * v)
    max_W0 = W_0.subs(v, sp.Rational(1, 3))
    assert max_W0 == sp.Rational(2, 3)
    # [CORRECTED-4D] Preserved code had: diff = sp.factor(W_0 - 2*W_s/2);
    # assert diff == sp.Rational(1,4)*s**2*v*(1-v)**2  — FALSE as written
    # (2*W_s/2 == W_s). Correct identity: W_0 - 2*W_s == (1/2)*s^2*v*(1-v)^2.
    # NOTE: the comparison must be by expansion, not structural == :
    # sp.factor gives s**2*v*(v-1)**2/2, which equals (1/2)*s**2*v*(1-v)**2
    # only after expansion ((v-1)**2 == (1-v)**2).
    diff = sp.factor(W_0 - 2 * W_s)
    assert sp.expand(diff - sp.Rational(1, 2) * s**2 * v * (1 - v)**2) == 0
    print("[BATCH 4D PASS] Parabolic ridge M_hex(1, d, -(1 - d²)) = 1 and 2 W_s(ν) ≤ 2/3 < 12 - 8√2 verified over Q.")


def run_batch4_original_assert():
    """Demonstrate that the preserved §6.3 4D assert fails as written."""
    s, v = sp.Symbol("s"), sp.Symbol("v")
    W_s = sp.Rational(1, 4) * (1 - v) * (1 + (3 - s**2) * v + s**2 * v**2)
    W_0 = sp.Rational(1, 2) * (1 - v) * (1 + 3 * v)
    diff = sp.factor(W_0 - 2 * W_s / 2)
    try:
        assert diff == sp.Rational(1, 4) * s**2 * v * (1 - v)**2
        print("ORIGINAL 4D assert: unexpectedly PASSED")
    except AssertionError:
        print("ORIGINAL 4D assert: FAILED as written (AssertionError)")
        print(f"  W_0 - 2*W_s/2 = {diff}")
        print(f"  asserted value = (1/4)*s^2*v*(1-v)^2 = "
              f"{sp.factor(sp.Rational(1, 4) * s**2 * v * (1 - v)**2)}")


if __name__ == "__main__":
    print("=== (1) Symbolic 4D identity ===")
    symbolic_4d_identity()
    print()
    print("=== (2) Original §6.3 4D assert, as written ===")
    run_batch4_original_assert()
    print()
    print("=== (3) §6.3 Batch 4 function with ONLY the 4D assert corrected ===")
    run_batch4_hexagonal_supremum_audit_CORRECTED()
