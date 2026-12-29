#!/usr/bin/env python3
"""Exact finite-difference cut audit for (alpha,beta,gamma)=(-1,1,1).

Enumerates all affine-dependence circuits on the rational simplex grid
{(i/8,j/8): i,j >= 0, i+j <= 8}. For affine functions in (p,q), minimal
nonzero dependencies have support size 3 (collinear triples) or 4 (rank-3
four-point circuits). All arithmetic in cut evaluation is integer/Fraction.
This finite search is not a proof of the globally sharp lower bound.
"""
from fractions import Fraction
from itertools import combinations
from math import gcd
import json
from pathlib import Path

N = 8
ALPHA, BETA, GAMMA = -1, 1, 1
BASELINE = Fraction(1, 4)

# Scaled integer points (i,j) represent (p,q)=(i/N,j/N).
POINTS = [(i, j) for i in range(N + 1) for j in range(N + 1 - i)]

def det3(cols):
    a, b, c = cols
    return (a[0] * (b[1]*c[2] - b[2]*c[1])
            - a[1] * (b[0]*c[2] - b[2]*c[0])
            + a[2] * (b[0]*c[1] - b[1]*c[0]))

def gcd_many(vals):
    g = 0
    for v in vals:
        g = gcd(g, abs(v))
    return g

def q_scaled(pt):
    i, j = pt
    return ALPHA*i*i + BETA*i*j + GAMMA*j*j

def cut_for(points, weights):
    """Return 2*|sum w Q(p,q)|/sum|w| exactly."""
    assert sum(weights) == 0
    assert sum(w*p[0] for w, p in zip(weights, points)) == 0
    assert sum(w*p[1] for w, p in zip(weights, points)) == 0
    den = sum(abs(w) for w in weights)
    assert den > 0
    # Q(p,q) = q_scaled/N^2
    return Fraction(2 * abs(sum(w*q_scaled(p) for w, p in zip(weights, points))), den*N*N)

def primitive(vals):
    g = gcd_many(vals)
    if not g:
        return vals
    vals = [v // g for v in vals]
    # Sign normalization is only for reproducible reporting.
    first = next(v for v in vals if v)
    return [-v for v in vals] if first < 0 else vals

best4 = Fraction(0)
best4_record = None
count4 = 0
above_baseline4 = 0
for comb in combinations(POINTS, 4):
    cols = [(1, i, j) for i, j in comb]
    weights = [((-1)**k) * det3([cols[t] for t in range(4) if t != k]) for k in range(4)]
    if not any(weights):
        continue  # Rank <= 2; its minimal dependencies are covered by triples.
    weights = primitive(weights)
    cut = cut_for(comb, weights)
    count4 += 1
    if cut > BASELINE:
        above_baseline4 += 1
    if cut > best4:
        best4 = cut
        best4_record = (comb, weights)

best3 = Fraction(0)
best3_record = None
count3 = 0
above_baseline3 = 0
for comb in combinations(POINTS, 3):
    cols = [(1, i, j) for i, j in comb]
    if det3(cols) != 0:
        continue
    # Collinear triple: affine dependence weights are coordinate differences
    # along any varying coordinate, hence annihilate 1,p,q.
    coord = [p[0] for p in comb]
    if len(set(coord)) == 1:
        coord = [p[1] for p in comb]
    weights = primitive([coord[1]-coord[2], coord[2]-coord[0], coord[0]-coord[1]])
    if not any(weights):
        continue
    cut = cut_for(comb, weights)
    count3 += 1
    if cut > BASELINE:
        above_baseline3 += 1
    if cut > best3:
        best3 = cut
        best3_record = (comb, weights)

best = max(best3, best4)
if best == best4:
    best_record = best4_record
    support_size = 4
else:
    best_record = best3_record
    support_size = 3
points, weights = best_record
cut = cut_for(points, weights)

# Recheck the best certificate explicitly in unscaled rational coordinates.
points_pq = [(Fraction(i, N), Fraction(j, N)) for i, j in points]
assert sum(weights) == 0
assert sum(w*p for w, (p, q) in zip(weights, points_pq)) == 0
assert sum(w*q for w, (p, q) in zip(weights, points_pq)) == 0
Q_values = [ALPHA*p*p + BETA*p*q + GAMMA*q*q for p, q in points_pq]
weighted_Q = sum(w*q for w, q in zip(weights, Q_values))
assert abs(2*weighted_Q) / sum(abs(w) for w in weights) == cut
assert cut == Fraction(25, 64)
assert cut > BASELINE

result = {
    "status": "EXACT_FINITE_SEARCH_COMPLETE",
    "scope": "all minimal affine-dependence circuits supported on the denominator-8 simplex grid",
    "coefficients": [ALPHA, BETA, GAMMA],
    "grid_denominator": N,
    "grid_point_count": len(POINTS),
    "four_point_rank3_circuits_evaluated": count4,
    "four_point_cuts_strictly_above_1_4": above_baseline4,
    "collinear_three_point_circuits_evaluated": count3,
    "three_point_cuts_strictly_above_1_4": above_baseline3,
    "baseline_lower_bound": str(BASELINE),
    "best_cut": str(cut),
    "best_cut_decimal": float(cut),
    "best_cut_support_size": support_size,
    "best_points_pq": [[str(p), str(q)] for p, q in points_pq],
    "best_integer_weights": weights,
    "sum_weights": sum(weights),
    "weighted_p": str(sum(w*p for w, (p, q) in zip(weights, points_pq))),
    "weighted_q": str(sum(w*q for w, (p, q) in zip(weights, points_pq))),
    "quadratic_values": [str(q) for q in Q_values],
    "weighted_quadratic_sum": str(weighted_Q),
    "sum_abs_weights": sum(abs(w) for w in weights),
    "cut_identity": "2*abs(sum(w_i*Q(p_i,q_i)))/sum(abs(w_i))",
    "search_conclusion": "IMPROVEMENT FOUND IN SEARCHED FAMILY; no global optimality claim",
    "resulting_bracket_if_reported_J_3_4_witness_is_valid": [str(cut), "3/4"],
    "gap_if_reported_witness_is_valid": str(Fraction(3,4)-cut),
    "witness_status": "REPORTED / NOT INDEPENDENTLY VERIFIED HERE",
}
out = Path(__file__).with_name("finite_difference_cut_audit_den8_result.json")
out.write_text(json.dumps(result, indent=2) + "\n")
print(json.dumps(result, indent=2))
