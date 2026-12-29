#!/usr/bin/env python3
"""
Track B Controlled Search Driver (v0.1)
NQE Stage 3A — 32-dimensional reduced chart

Staged low-denominator lattice search that feeds candidates
into track_b_verifier.verify_candidate.

Design principles (epistemic):
- Exact rational arithmetic only.
- Every candidate is filtered by the fail-closed verifier.
- Trivial (objective == 0) and infeasible points are discarded.
- Only non-trivial feasible points are reported.
"""

import itertools
import sympy as sp
from track_b_verifier import verify_candidate, report

Rational = sp.Rational

def make_grid(values):
    """Return list of exact Rationals."""
    return [Rational(v) for v in values]

def run_search(
    fixed_pos=Rational(1, 4),
    obj_values=None,
    internal_values=None,
    max_candidates=5000,
    objective_threshold=None,
    verbose=True
):
    """
    Staged lattice search.

    Parameters
    ----------
    fixed_pos : Rational
        Positive value assigned to pure non-negativity coordinates
        that appear in many 1x1 minors (k0, k3, k8, k15, k18, k23, ...).
    obj_values : list of Rational or None
        Values to sample for k14 and k29 (the objective directions).
        Default: a small negative-to-positive set.
    internal_values : list of Rational or None
        Values for the remaining free coordinates.
        Default: coarse low-denominator set.
    max_candidates : int
        Hard safety limit on the number of points generated.
    objective_threshold : Rational-compatible or None
        Passed through to the verifier for competitiveness flagging.
    """
    if obj_values is None:
        obj_values = make_grid([-1, -Rational(1,2), -Rational(1,4), 0, Rational(1,4)])
    else:
        obj_values = make_grid(obj_values)

    if internal_values is None:
        internal_values = make_grid([-Rational(1,2), 0, Rational(1,2)])
    else:
        internal_values = make_grid(internal_values)

    # Indices that we treat as "pure non-negativity anchors"
    # (appear as pure 1x1 diagonals in the simple localizers)
    anchor_indices = [0, 3, 8, 15, 18, 23]   # k0, k3, k8, k15, k18, k23

    # Objective directions
    obj_indices = [14, 29]                    # k14 = eta_P, k29 = eta_Q

    # Everything else is "internal"
    all_indices = set(range(32))
    internal_indices = sorted(all_indices - set(anchor_indices) - set(obj_indices))

    if verbose:
        print(f"Anchor indices (fixed to {fixed_pos}): {anchor_indices}")
        print(f"Objective indices (sampled): {obj_indices}")
        print(f"Internal indices (sampled): {internal_indices}")
        print(f"Objective grid: {obj_values}")
        print(f"Internal grid: {internal_values}")
        print()

    # Pre-build the fixed part of the vector
    base = [Rational(0)] * 32
    for i in anchor_indices:
        base[i] = fixed_pos

    # Generate combinations
    # We sample obj_values for both k14 and k29 independently,
    # and internal_values for the internal coordinates.
    # To keep the first run tractable we sample only a subset of internals
    # or use a very coarse grid and early termination.

    # For v0.1 we fix most internal variables to 0 and only vary a few
    # key coupled ones + the objective directions. This is a controlled
    # first probe, not a full lattice.

    # Key internal variables that appear in many coupled minors
    key_internal = [1, 2, 4, 5, 6, 7, 9, 10, 11, 12, 13,
                    16, 17, 19, 20, 21, 22, 24, 25, 26, 27, 28, 30, 31]

    # For the very first run we will only vary:
    #   k14, k29 (objective)
    #   and a small subset of key internals on a coarse grid
    # while holding the rest of the internals at 0.

    vary_internal = [6, 7, 11, 12, 13, 21, 22, 26, 27, 28]  # most coupled
    fixed_internal = [i for i in key_internal if i not in vary_internal]

    for i in fixed_internal:
        base[i] = Rational(0)

    candidates_tested = 0
    feasible_nontrivial = []

    # Cartesian product over objective and the vary_internal set
    grids = [obj_values, obj_values] + [internal_values] * len(vary_internal)
    total_possible = 1
    for g in grids:
        total_possible *= len(g)
    if verbose:
        print(f"Total lattice points in this probe: {total_possible}")
        print(f"Hard limit: {max_candidates}")
        print()

    for vals in itertools.product(*grids):
        if candidates_tested >= max_candidates:
            if verbose:
                print(f"Reached max_candidates={max_candidates}; stopping.")
            break

        k = base.copy()
        k[14] = vals[0]
        k[29] = vals[1]
        for idx, v in zip(vary_internal, vals[2:]):
            k[idx] = v

        candidates_tested += 1
        res = verify_candidate(k, objective_threshold=objective_threshold)

        if res["feasible"] and not res["is_trivial"]:
            feasible_nontrivial.append(res)
            if verbose:
                print("--- Non-trivial feasible candidate found ---")
                print(report(res))
                print()

    if verbose:
        print("=" * 60)
        print(f"Candidates tested     : {candidates_tested}")
        print(f"Non-trivial feasible  : {len(feasible_nontrivial)}")
        if feasible_nontrivial:
            best = min(feasible_nontrivial, key=lambda r: r["objective"])
            print(f"Best objective found  : {best['objective']}")
        print("=" * 60)

    return feasible_nontrivial


if __name__ == "__main__":
    print("Track B Search Driver v0.1 — controlled first probe")
    print("Using fixed_pos = 1/4, coarse internal grid, modest max_candidates")
    print()
    results = run_search(
        fixed_pos=Rational(1, 4),
        obj_values=[-1, -Rational(1, 2), -Rational(1, 4), 0],
        internal_values=[-Rational(1, 2), 0, Rational(1, 2)],
        max_candidates=2000,
        objective_threshold=None,
        verbose=True
    )
