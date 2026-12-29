#!/usr/bin/env python3
"""
Track B Exact-Arithmetic Verification Harness — CORRECTED
NQE Stage 3A — 32-dimensional reduced affine chart
File: track_b_verifier_CORRECTED_2026-11-25.py
Date: 25 November 2026

BASE: track_b_verifier.py v1.1 (Drive id 1S_7yX7lDxm1N0F5F9lV4V9Evm1EgwAsS,
modified 15 Oct 2026 23:44:53 UTC), which is the later of the two Drive
versions. The 23:42 version (id 1AK62uytJTKqmWFKO2gk_qWlOF_NAjxWZ) differs
from v1.1 only cosmetically (see report.md §1): same chart, same bugs.

CHANGES vs v1.1 — ONLY the following, each marked [CORRECTED] below.
Nothing else in the chart mapping or the minor-evaluation logic was touched:

  [CORRECTED-1] S0P inhomogeneous constants restored (v4.59.0 §7.5.2):
      a22 += 1, a23 += 1/2, a33 += -1.
      The originals omitted the RREF right-hand-side constants, i.e. they
      computed x_6, x_7, x_11 without the constants 1, 1/2, -1.
  [CORRECTED-2] S0Q inhomogeneous constants restored (v4.59.0 §7.5.2):
      b22 += -1, b23 += -1/2, b33 += +1.
      The originals omitted the constants -1, -1/2, +1 in x_46, x_47, x_51.
  [CORRECTED-3] Dual objective sign fixed (v4.59.0 §7.5.1; Forensic Audit
      Thm 1): the dual bound is -(eta_P + eta_Q) = -(k[14] + k[29]), NOT
      k[14] + k[29]. The originals reported objective = k14 + k29 and
      tested competitiveness against that, so a loose bound of 60 was
      reported as -60 and flagged "competitive" vs 25/64. The raw sum
      eta_P + eta_Q is still returned (as "eta_sum") for transparency;
      "objective" is now the true dual bound, and "is_competitive" is
      tested against it.

ADDED (new code, clearly marked [ADDED]; the original verify_candidate
code path above is unchanged apart from [CORRECTED-1..3]):
  - build_x82(k): full 82-variable vector from the §7.5.2 affine formulas
    (exact fractions.Fraction arithmetic).
  - rref_residuals(x82): the 30 stationarity residuals against the
    verbatim §6.3 RREF rows (stage3a7_rational_reduction.txt at H*).
  - exact_principal_minor_audit(blocks): the §6.3 combinations-based
    audit (defined twice in v4.59.0 §6.3, called never) — now actually
    called. Applied to the eight UNPRUNED blocks (S0P/S0Q as 6x6 with
    rows/columns 4-6 identically zero; S1/S2/S3 as 3x3): 168 minors.
  - verify_candidate_full(k): verify_candidate + 82-vector + residuals
    + unpruned 168-minor audit, in one result dict.
  - batch3c_check(): the Batch 3C check v4.59.0 §6.3 claimed but never
    performed (its free_vals were built and never used; it printed PASS
    unconditionally). This function prints PASS only if every check passes.

Epistemic rules (unchanged from the originals):
- All arithmetic over QQ (SymPy Rational in verify_candidate;
  fractions.Fraction in the added audit code). No floating point.
- Feasibility = EVERY principal minor of all eight Gram blocks >= 0.
- A dual bound far above the primal lower bound does NOT by itself cause
  rejection, but it is reported as what it is: k_feas is a feasibility
  witness only. It does NOT prove the supremum and does NOT close the gap.

Usage:
    python3 track_b_verifier_CORRECTED_2026-11-25.py   # runs k_feas + self-test
    # (import by file path with importlib; the filename contains dashes,
    # so it is not a plain importable module name — see batch3c_check.py)
"""

import sympy as sp
from fractions import Fraction
from itertools import combinations
from typing import Dict, Any, Sequence, Union, Optional

Rational = sp.Rational
Matrix = sp.Matrix

# ---------------------------------------------------------------------------
# k_feas as recorded in v4.59.0 §7.5.3 / §6.3 (p_free, q_free, bary_free).
# Chart order: P free (x21,x22,x23,x27,x28,x29,x30,x31,x33,x34,x35,x36,x37,
# x38,x39), Q free (x61,x62,x63,x67,x68,x69,x70,x71,x73,x74,x75,x76,x77,
# x78,x79), barycentre (x80,x81).
# ---------------------------------------------------------------------------
K_FEAS = [Fraction(2), Fraction(-1, 2), Fraction(0), Fraction(8), Fraction(0),
          Fraction(-1), Fraction(0), Fraction(0), Fraction(0), Fraction(0),
          Fraction(0), Fraction(1), Fraction(1, 2), Fraction(1, 4),
          Fraction(-30),
          Fraction(10), Fraction(-3, 2), Fraction(-1), Fraction(0), Fraction(0),
          Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(0),
          Fraction(0), Fraction(1), Fraction(1, 2), Fraction(1, 4),
          Fraction(-30),
          Fraction(0), Fraction(0)]


def _R(x):
    """Convert to exact Rational."""
    if isinstance(x, sp.Rational):
        return x
    return Rational(x)


def verify_candidate(k_in: Sequence[Union[int, float, str, sp.Rational]],
                     objective_threshold: Optional[Union[int, float, str, sp.Rational]] = None
                     ) -> Dict[str, Any]:
    """
    Exact verification of a candidate point on the 32D chart.

    Parameters
    ----------
    k_in : sequence of length 32
        The free parameters k[0] ... k[31].
    objective_threshold : Rational-compatible or None
        If supplied, is_competitive = (dual bound <= threshold).
        The threshold is compared against the TRUE dual bound
        -(eta_P + eta_Q), NOT against eta_P + eta_Q.

    Returns
    -------
    dict with keys:
        feasible          : bool
        objective         : Rational  (TRUE dual bound -(k14 + k29))
        eta_sum           : Rational  (k14 + k29 = eta_P + eta_Q, raw)
        is_trivial        : bool      (True iff dual bound == 0)
        is_competitive    : bool | None
        blocks_psd        : dict[str, bool]
        violated_minors   : list of (block_name, minor_description, value)
        k                 : list of Rational
    """
    if len(k_in) != 32:
        raise ValueError(f"Expected 32 free parameters, got {len(k_in)}")

    k = [_R(x) for x in k_in]

    # ------------------------------------------------------------------
    # Reconstruct the eight Gram blocks
    # ------------------------------------------------------------------
    S2P = Matrix([
        [k[3],  k[4],  k[5]],
        [k[4],  k[6],  k[7]],
        [k[5],  k[7],  k[13]]
    ])

    S3P = Matrix([
        [k[8],  k[9],  k[10]],
        [k[9],  k[11], k[12]],
        [k[10], k[12], k[13]]
    ])

    S2Q = Matrix([
        [k[18], k[19], k[20]],
        [k[19], k[21], k[22]],
        [k[20], k[22], k[28]]
    ])

    S3Q = Matrix([
        [k[23], k[24], k[25]],
        [k[24], k[26], k[27]],
        [k[25], k[27], k[28]]
    ])

    s1p_23 = -Rational(1, 2) * k[6] + Rational(1, 2) * k[11] + k[12]
    s1p_33 = -2 * k[7] + 2 * k[12] + k[13]
    S1P = Matrix([
        [k[0],  k[1],   k[2]],
        [k[1],  k[11],  s1p_23],
        [k[2],  s1p_23, s1p_33]
    ])

    s1q_23 = -Rational(1, 2) * k[21] + Rational(1, 2) * k[26] + k[27]
    s1q_33 = -2 * k[22] + 2 * k[27] + k[28]
    S1Q = Matrix([
        [k[15], k[16],  k[17]],
        [k[16], k[26],  s1q_23],
        [k[17], s1q_23, s1q_33]
    ])

    a11 = -k[8] - k[14]
    a12 = -Rational(1, 2) * k[0] + Rational(1, 2) * k[8] - k[9] - Rational(1, 2) * k[30]
    a13 = -Rational(1, 2) * k[3] + Rational(1, 2) * k[8] - k[10] - Rational(1, 2) * k[31]
    # [CORRECTED-1] §7.5.2: x_6  = 1 - 2*x_22 + 2*x_34 - x_36  (constant +1 was omitted)
    a22 = -2 * k[1] + 2 * k[9] - k[11] + 1
    # [CORRECTED-1] §7.5.2: x_7  = 1/2 - x_23 - x_28 + x_34 + x_35 - x_37  (constant +1/2 was omitted)
    a23 = -k[2] - k[4] + k[9] + k[10] - k[12] + Rational(1, 2)
    # [CORRECTED-1] §7.5.2: x_11 = -1 - 2*x_29 + 2*x_35 - x_38  (constant -1 was omitted)
    a33 = -2 * k[5] + 2 * k[10] - k[13] - 1
    S0P = Matrix([
        [a11, a12, a13],
        [a12, a22, a23],
        [a13, a23, a33]
    ])

    b11 = -k[23] - k[29]
    b12 = -Rational(1, 2) * k[15] + Rational(1, 2) * k[23] - k[24] + Rational(1, 2) * k[30]
    b13 = -Rational(1, 2) * k[18] + Rational(1, 2) * k[23] - k[25] + Rational(1, 2) * k[31]
    # [CORRECTED-2] §7.5.2: x_46 = -1 - 2*x_62 + 2*x_74 - x_76  (constant -1 was omitted)
    b22 = -2 * k[16] + 2 * k[24] - k[26] - 1
    # [CORRECTED-2] §7.5.2: x_47 = -1/2 - x_63 - x_68 + x_74 + x_75 - x_77  (constant -1/2 was omitted)
    b23 = -k[17] - k[19] + k[24] + k[25] - k[27] - Rational(1, 2)
    # [CORRECTED-2] §7.5.2: x_51 = 1 - 2*x_69 + 2*x_75 - x_78  (constant +1 was omitted)
    b33 = -2 * k[20] + 2 * k[25] - k[28] + 1
    S0Q = Matrix([
        [b11, b12, b13],
        [b12, b22, b23],
        [b13, b23, b33]
    ])

    blocks = {
        "S0P": S0P, "S1P": S1P, "S2P": S2P, "S3P": S3P,
        "S0Q": S0Q, "S1Q": S1Q, "S2Q": S2Q, "S3Q": S3Q,
    }

    # ------------------------------------------------------------------
    # Exact principal-minor evaluation (unchanged from v1.1)
    # ------------------------------------------------------------------
    violated = []
    blocks_psd = {}

    for name, M in blocks.items():
        n = M.rows
        is_psd = True
        for i in range(n):
            val = M[i, i]
            if val < 0:
                is_psd = False
                violated.append((name, f"1x1 diag[{i}]", val))
        for i in range(n):
            for j in range(i + 1, n):
                det2 = M[i, i] * M[j, j] - M[i, j] ** 2
                if det2 < 0:
                    is_psd = False
                    violated.append((name, f"2x2 [{i},{j}]", det2))
        if n == 3:
            det3 = M.det()
            if det3 < 0:
                is_psd = False
                violated.append((name, "3x3 det", det3))
        blocks_psd[name] = is_psd

    feasible = all(blocks_psd.values())
    # [CORRECTED-3] True dual bound per §7.5.1: -(eta_P + eta_Q) = -(k14 + k29).
    # The originals reported objective = k14 + k29 (wrong sign).
    eta_sum = k[14] + k[29]
    objective = -eta_sum
    is_trivial = (objective == 0)

    is_competitive = None
    if objective_threshold is not None:
        is_competitive = (objective <= _R(objective_threshold))

    return {
        "feasible": feasible,
        "objective": objective,
        "eta_sum": eta_sum,
        "is_trivial": is_trivial,
        "is_competitive": is_competitive,
        "blocks_psd": blocks_psd,
        "violated_minors": violated,
        "k": k,
    }


def report(result: Dict[str, Any]) -> str:
    """Human-readable summary."""
    lines = []
    lines.append(f"Feasible (all 8 blocks PSD): {result['feasible']}")
    lines.append(f"Dual bound -(eta_P + eta_Q) : {result['objective']}")
    lines.append(f"eta_P + eta_Q (raw sum)     : {result['eta_sum']}")
    lines.append(f"Trivial objective (exactly 0): {result['is_trivial']}")
    if result['is_competitive'] is not None:
        lines.append(f"Competitive vs threshold   : {result['is_competitive']}")
    lines.append("Block PSD status:")
    for name, ok in result['blocks_psd'].items():
        lines.append(f"  {name}: {'PASS' if ok else 'FAIL'}")
    if result['violated_minors']:
        lines.append("Violated minors:")
        for blk, desc, val in result['violated_minors']:
            lines.append(f"  {blk} {desc} = {val}")
    else:
        lines.append("No violated minors.")
    return "\n".join(lines)


# ===========================================================================
# [ADDED] Full 82-variable reconstruction, RREF residuals, unpruned audit.
# All arithmetic here is exact fractions.Fraction. No SymPy, no floats.
# ===========================================================================

# Chart order of the 32 free coordinates, as x-indices in the 82-vector.
_CHART_X = [21, 22, 23, 27, 28, 29, 30, 31, 33, 34, 35, 36, 37, 38, 39,
            61, 62, 63, 67, 68, 69, 70, 71, 73, 74, 75, 76, 77, 78, 79,
            80, 81]

# The 30 identically-zero entries (§7.5.2 zero list).
_ZERO_X = [3, 4, 5, 8, 9, 10, 12, 13, 14, 15, 16, 17, 18, 19, 20,
           43, 44, 45, 48, 49, 50, 52, 53, 54, 55, 56, 57, 58, 59, 60]


def build_x82(k_in) -> list:
    """Reconstruct the full 82-variable vector x_0..x_81 from the 32D chart.

    Dependent variables from the §7.5.2 affine formulas at H* (A=-1,B=-1,C=1).
    """
    k = [Fraction(v) if not isinstance(v, Fraction) else v for v in k_in]
    if len(k) != 32:
        raise ValueError(f"Expected 32 free parameters, got {len(k)}")
    x = [Fraction(0)] * 82
    for ki, xi in zip(k, _CHART_X):
        x[xi] = ki
    F = Fraction
    # Measure P dependent entries (§7.5.2)
    x[0] = -x[33] - x[39]
    x[1] = -F(1, 2) * x[21] + F(1, 2) * x[33] - x[34] - F(1, 2) * x[80]
    x[2] = -F(1, 2) * x[27] + F(1, 2) * x[33] - x[35] - F(1, 2) * x[81]
    x[6] = 1 - 2 * x[22] + 2 * x[34] - x[36]
    x[7] = F(1, 2) - x[23] - x[28] + x[34] + x[35] - x[37]
    x[11] = -1 - 2 * x[29] + 2 * x[35] - x[38]
    x[24] = x[36]
    x[25] = -F(1, 2) * x[30] + F(1, 2) * x[36] + x[37]
    x[26] = -2 * x[31] + 2 * x[37] + x[38]
    x[32] = x[38]
    # Measure Q dependent entries (§7.5.2)
    x[40] = -x[73] - x[79]
    x[41] = -F(1, 2) * x[61] + F(1, 2) * x[73] - x[74] + F(1, 2) * x[80]
    x[42] = -F(1, 2) * x[67] + F(1, 2) * x[73] - x[75] + F(1, 2) * x[81]
    x[46] = -1 - 2 * x[62] + 2 * x[74] - x[76]
    x[47] = -F(1, 2) - x[63] - x[68] + x[74] + x[75] - x[77]
    x[51] = 1 - 2 * x[69] + 2 * x[75] - x[78]
    x[64] = x[76]
    x[65] = -F(1, 2) * x[70] + F(1, 2) * x[76] + x[77]
    x[66] = -2 * x[71] + 2 * x[77] + x[78]
    x[72] = x[78]
    # Zeros are already 0 by construction; assert the zero list holds.
    assert all(x[j] == 0 for j in _ZERO_X)
    return x


# The 30 RREF rows, verbatim from v4.59.0 §6.3 run_track_a1_and_a2_audit
# (stage3a7_rational_reduction.txt at H*). Format: (pivot_col,
# {free_col: coeff}, rhs). Row i is: x_pivot + sum(coeff * x_free) = rhs.
_RREF_ROWS = [
    (0,  {33: 1, 39: 1}, 0),
    (1,  {21: Fraction(1, 2), 33: Fraction(-1, 2), 34: 1, 80: Fraction(1, 2)}, 0),
    (2,  {27: Fraction(1, 2), 33: Fraction(-1, 2), 35: 1, 81: Fraction(1, 2)}, 0),
    (3,  {6: Fraction(1, 2), 22: 1, 34: -1, 36: Fraction(1, 2)}, Fraction(1, 2)),
    (4,  {7: 1, 23: 1, 28: 1, 34: -1, 35: -1, 37: 1}, Fraction(1, 2)),
    (5,  {11: Fraction(1, 2), 29: 1, 35: -1, 38: Fraction(1, 2)}, Fraction(-1, 2)),
    (8,  {24: Fraction(1, 2), 36: Fraction(-1, 2)}, 0),
    (9,  {12: 1, 25: 1, 30: Fraction(1, 2), 36: Fraction(-1, 2), 37: -1}, 0),
    (10, {13: 1, 26: Fraction(1, 2), 31: 1, 37: -1, 38: Fraction(-1, 2)}, 0),
    (14, {32: Fraction(1, 2), 38: Fraction(-1, 2)}, 0),
    (15, {}, 0), (16, {}, 0), (17, {18: Fraction(1, 2)}, 0), (19, {}, 0), (20, {}, 0),
    (40, {73: 1, 79: 1}, 0),
    (41, {61: Fraction(1, 2), 73: Fraction(-1, 2), 74: 1, 80: Fraction(-1, 2)}, 0),
    (42, {67: Fraction(1, 2), 73: Fraction(-1, 2), 75: 1, 81: Fraction(-1, 2)}, 0),
    (43, {46: Fraction(1, 2), 62: 1, 74: -1, 76: Fraction(1, 2)}, Fraction(-1, 2)),
    (44, {47: 1, 63: 1, 68: 1, 74: -1, 75: -1, 77: 1}, Fraction(-1, 2)),
    (45, {51: Fraction(1, 2), 69: 1, 75: -1, 78: Fraction(1, 2)}, Fraction(1, 2)),
    (48, {64: Fraction(1, 2), 76: Fraction(-1, 2)}, 0),
    (49, {52: 1, 65: 1, 70: Fraction(1, 2), 76: Fraction(-1, 2), 77: -1}, 0),
    (50, {53: 1, 66: Fraction(1, 2), 71: 1, 77: -1, 78: Fraction(-1, 2)}, 0),
    (54, {72: Fraction(1, 2), 78: Fraction(-1, 2)}, 0),
    (55, {}, 0), (56, {}, 0), (57, {58: Fraction(1, 2)}, 0), (59, {}, 0), (60, {}, 0),
]


def rref_residuals(x82) -> list:
    """Residual of each of the 30 RREF stationarity equations (exact)."""
    res = []
    for pivot, terms, rhs in _RREF_ROWS:
        val = x82[pivot] + sum(Fraction(c) * x82[j] for j, c in terms.items()) - Fraction(rhs)
        res.append(val)
    return res


def _det_fraction(M):
    """Exact determinant of a small matrix of Fractions (Bareiss)."""
    n = len(M)
    if n == 0:
        return Fraction(1)
    A = [row[:] for row in M]
    det_sign = 1
    prev = Fraction(1)
    for k in range(n - 1):
        if A[k][k] == 0:
            piv = next((i for i in range(k + 1, n) if A[i][k] != 0), None)
            if piv is None:
                return Fraction(0)
            A[k], A[piv] = A[piv], A[k]
            det_sign = -det_sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) / prev
            A[i][k] = Fraction(0)
        prev = A[k][k]
        if prev == 0:
            return Fraction(0)
    return det_sign * A[n - 1][n - 1]


def exact_principal_minor_audit(blocks):
    """[ADDED] The §6.3 exact_principal_minor_audit, now actually called.

    blocks: dict name -> square matrix (list of lists of Fraction).
    Enumerates every principal minor of every block (all orders 1..n).
    Returns {"minor_count", "violations", "psd_pass"}.
    """
    report_list, violations = [], []
    for name, M in blocks.items():
        n = len(M)
        for r in range(1, n + 1):
            for indices in combinations(range(n), r):
                sub = [[M[i][j] for j in indices] for i in indices]
                det_val = _det_fraction(sub)
                rec = {"block": name, "indices": tuple(i + 1 for i in indices),
                       "order": r, "det": det_val}
                report_list.append(rec)
                if det_val < 0:
                    violations.append(rec)
    return {"minor_count": len(report_list), "violations": violations,
            "psd_pass": len(violations) == 0}


def build_unpruned_blocks(x82):
    """[ADDED] The eight UNPRUNED Gram blocks from the 82-vector.

    S0P/S0Q are 6x6 (rows/cols 4-6 identically zero for k_feas, per the
    §7.5.2 zero list); S1/S2/S3 are 3x3. Symmetric layout x_40..x_60 for
    S0Q mirrors x_0..x_20 for S0P.
    """
    # S0 blocks are stored row-major symmetric: index (r,c) -> base + tri(r,c)
    def s0(base):
        idx = [[0, 1, 2, 3, 4, 5],
               [1, 6, 7, 8, 9, 10],
               [2, 7, 11, 12, 13, 14],
               [3, 8, 12, 15, 16, 17],
               [4, 9, 13, 16, 18, 19],
               [5, 10, 14, 17, 19, 20]]
        return [[x82[base + idx[r][c]] for c in range(6)] for r in range(6)]
    def s3(base):
        return [[x82[base], x82[base + 1], x82[base + 2]],
                [x82[base + 1], x82[base + 3], x82[base + 4]],
                [x82[base + 2], x82[base + 4], x82[base + 5]]]
    return {
        "S0P": s0(0), "S1P": s3(21), "S2P": s3(27), "S3P": s3(33),
        "S0Q": s0(40), "S1Q": s3(61), "S2Q": s3(67), "S3Q": s3(73),
    }


def verify_candidate_full(k_in, objective_threshold=None):
    """[ADDED] Full check: 32D chart minors (56 active) + 82-vector +
    30 RREF residuals + unpruned 168-minor audit."""
    base = verify_candidate(k_in, objective_threshold=objective_threshold)
    x82 = build_x82(k_in)
    residuals = rref_residuals(x82)
    blocks = build_unpruned_blocks(x82)
    audit = exact_principal_minor_audit(blocks)
    per_block = {}
    for name, M in blocks.items():
        per_block[name] = exact_principal_minor_audit({name: M})
    base.update({
        "x82": x82,
        "rref_residuals": residuals,
        "rref_pass_count": sum(1 for r in residuals if r == 0),
        "rref_total": len(residuals),
        "unpruned_minor_count": audit["minor_count"],
        "unpruned_violations": audit["violations"],
        "unpruned_psd_pass": audit["psd_pass"],
        "unpruned_per_block": {n: (a["minor_count"], len(a["violations"]))
                               for n, a in per_block.items()},
        "active_minor_count": 56,
        "active_violations": len(base["violated_minors"]),
    })
    return base


def batch3c_check(k_in=K_FEAS, objective_threshold=Fraction(25, 64)):
    """[ADDED] The Batch 3C check v4.59.0 §6.3 claimed but never performed.

    Returns (passed: bool, result: dict). Prints PASS only if ALL of:
      (a) all 56 active principal minors >= 0 (8 active 3x3 blocks),
      (b) all 168 unpruned principal minors >= 0 (6x6 S0 blocks included),
      (c) all 30 RREF stationarity residuals == 0.
    The dual bound is REPORTED, not asserted: competitiveness vs 25/64 is
    a separate flag and is False for k_feas (bound 60). A PASS here is a
    feasibility pass only; it does not prove the supremum.
    """
    res = verify_candidate_full(k_in, objective_threshold=objective_threshold)
    ok = (res["feasible"] and res["unpruned_psd_pass"]
          and res["rref_pass_count"] == res["rref_total"])
    print("[BATCH 3C CORRECTED] k_feas in Q32:")
    print(f"  active minors: {res['active_minor_count'] - res['active_violations']}"
          f"/{res['active_minor_count']} >= 0 across 8 active 3x3 blocks")
    print(f"  unpruned minors: {res['unpruned_minor_count'] - len(res['unpruned_violations'])}"
          f"/{res['unpruned_minor_count']} >= 0 across 8 unpruned blocks "
          f"(S0P/S0Q 6x6: 63 each; S1/S2/S3 3x3: 7 each)")
    print(f"  RREF residuals: {res['rref_pass_count']}/{res['rref_total']} zero")
    print(f"  dual bound -(eta_P + eta_Q) = {res['objective']} "
          f"(eta_P + eta_Q = {res['eta_sum']})")
    print(f"  competitive vs 25/64 (true bound): {res['is_competitive']}")
    print(f"  feasibility: {'PASS' if ok else 'FAIL'}"
          f" — feasibility only; does NOT prove the supremum")
    if ok:
        print("[BATCH 3C PASS] k_feas verified as a PSD-feasible point "
              "(feasibility only; dual bound 60, not 25/64).")
    else:
        print("[BATCH 3C FAIL] k_feas did not pass all checks.")
    return ok, res


if __name__ == "__main__":
    print("=== Corrected verifier: k_feas ===")
    ok, res = batch3c_check()
    print()
    print(report(verify_candidate(K_FEAS, objective_threshold=Fraction(25, 64))))
    print()
    print("=== Self-test: zero vector (expected: S0 blocks FAIL under corrected "
          "constants, since a33 = -1, b22 = -1) ===")
    res0 = verify_candidate([0] * 32)
    print(report(res0))
    print()
    print("Self-test complete.")
