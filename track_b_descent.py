#!/usr/bin/env python3
"""
Track B Quadratic-Prefilter Coordinate Descent (v0.1)
NQE Stage 3A — 32-dimensional reduced chart

Strategy:
- Start from a feasible seed (default: origin).
- Use only 1x1 and 2x2 principal minors as a fast exact filter.
- Attempt coordinate-wise steps that decrease the objective k14 + k29.
- Only candidates that pass the quadratic filter are sent to the
  full 168-minor verifier (track_b_verifier).
- All arithmetic remains exact over QQ.
"""

import sympy as sp
from track_b_verifier import verify_candidate, report

Rational = sp.Rational

def _R(x):
    return x if isinstance(x, sp.Rational) else Rational(x)

def quadratic_filter(k):
    """
    Exact 1x1 + 2x2 minor check for all eight blocks.
    Returns True if all such minors are non-negative.
    This is a necessary (but not sufficient) condition for PSD.
    """
    k = [_R(x) for x in k]

    def check_3x3_quad(a11, a12, a13, a22, a23, a33):
        if a11 < 0 or a22 < 0 or a33 < 0:
            return False
        if a11*a22 - a12**2 < 0:
            return False
        if a11*a33 - a13**2 < 0:
            return False
        if a22*a33 - a23**2 < 0:
            return False
        return True

    # S2P
    if not check_3x3_quad(k[3], k[4], k[5], k[6], k[7], k[13]):
        return False
    # S3P
    if not check_3x3_quad(k[8], k[9], k[10], k[11], k[12], k[13]):
        return False
    # S2Q
    if not check_3x3_quad(k[18], k[19], k[20], k[21], k[22], k[28]):
        return False
    # S3Q
    if not check_3x3_quad(k[23], k[24], k[25], k[26], k[27], k[28]):
        return False

    # S1P
    s1p_23 = -Rational(1,2)*k[6] + Rational(1,2)*k[11] + k[12]
    s1p_33 = -2*k[7] + 2*k[12] + k[13]
    if not check_3x3_quad(k[0], k[1], k[2], k[11], s1p_23, s1p_33):
        return False

    # S1Q
    s1q_23 = -Rational(1,2)*k[21] + Rational(1,2)*k[26] + k[27]
    s1q_33 = -2*k[22] + 2*k[27] + k[28]
    if not check_3x3_quad(k[15], k[16], k[17], k[26], s1q_23, s1q_33):
        return False

    # S0P
    a11 = -k[8] - k[14]
    a12 = -Rational(1,2)*k[0] + Rational(1,2)*k[8] - k[9] - Rational(1,2)*k[30]
    a13 = -Rational(1,2)*k[3] + Rational(1,2)*k[8] - k[10] - Rational(1,2)*k[31]
    a22 = -2*k[1] + 2*k[9] - k[11]
    a23 = -k[2] - k[4] + k[9] + k[10] - k[12]
    a33 = -2*k[5] + 2*k[10] - k[13]
    if not check_3x3_quad(a11, a12, a13, a22, a23, a33):
        return False

    # S0Q
    b11 = -k[23] - k[29]
    b12 = -Rational(1,2)*k[15] + Rational(1,2)*k[23] - k[24] + Rational(1,2)*k[30]
    b13 = -Rational(1,2)*k[18] + Rational(1,2)*k[23] - k[25] + Rational(1,2)*k[31]
    b22 = -2*k[16] + 2*k[24] - k[26]
    b23 = -k[17] - k[19] + k[24] + k[25] - k[27]
    b33 = -2*k[20] + 2*k[25] - k[28]
    if not check_3x3_quad(b11, b12, b13, b22, b23, b33):
        return False

    return True


def coordinate_descent(
    seed=None,
    step_sizes=None,
    max_iters=200,
    objective_threshold=None,
    verbose=True
):
    """
    Simple coordinate-wise descent attempting to decrease k14 + k29
    while preserving the quadratic minor conditions.
    """
    if seed is None:
        seed = [Rational(0)] * 32
    else:
        seed = [_R(x) for x in seed]

    if step_sizes is None:
        step_sizes = [Rational(1, 8), Rational(1, 16), Rational(1, 32)]

    current = seed[:]
    current_obj = current[14] + current[29]

    # Verify seed
    res = verify_candidate(current, objective_threshold=objective_threshold)
    if not res["feasible"]:
        if verbose:
            print("Seed is not fully PSD-feasible. Aborting.")
        return []

    if verbose:
        print(f"Starting from objective = {current_obj}")
        print(f"Seed trivial? {res['is_trivial']}")
        print()

    found = []
    if res["feasible"] and not res["is_trivial"]:
        found.append(res)

    # Coordinates we are willing to move (objective + a few coupled ones)
    movable = [14, 29, 0, 3, 8, 11, 13, 15, 18, 23, 26, 28]

    improved = True
    iters = 0
    while improved and iters < max_iters:
        improved = False
        iters += 1

        for idx in movable:
            for step in step_sizes:
                for direction in [-1, +1]:
                    # Prefer directions that decrease the objective
                    if idx in (14, 29) and direction > 0:
                        continue  # do not increase objective coordinates

                    trial = current[:]
                    trial[idx] = current[idx] + direction * step

                    # Fast quadratic filter
                    if not quadratic_filter(trial):
                        continue

                    # Full verification only if quadratic filter passes
                    res = verify_candidate(trial, objective_threshold=objective_threshold)
                    if res["feasible"]:
                        new_obj = res["objective"]
                        if new_obj < current_obj or (new_obj == current_obj and not res["is_trivial"] and (current[14]+current[29])==0):
                            current = trial
                            current_obj = new_obj
                            improved = True
                            if not res["is_trivial"]:
                                found.append(res)
                                if verbose:
                                    print(f"[iter {iters}] Improved to objective {new_obj}")
                                    print(report(res))
                                    print()
                            break  # take first improving step on this coordinate
                if improved:
                    break
            if improved:
                break

    if verbose:
        print("=" * 50)
        print(f"Iterations performed : {iters}")
        print(f"Final objective      : {current_obj}")
        print(f"Non-trivial feasible points found : {len(found)}")
        print("=" * 50)

    return found


if __name__ == "__main__":
    print("Track B Quadratic-Prefilter Coordinate Descent v0.1")
    print()
    results = coordinate_descent(
        seed=[0]*32,
        step_sizes=[Rational(1,4), Rational(1,8), Rational(1,16)],
        max_iters=100,
        objective_threshold=None,
        verbose=True
    )
