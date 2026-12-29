#!/usr/bin/env python3
"""Exact-rational checks for the Section 51 circuit and its affine adjustment.

This script checks the displayed rational identities and circuit arithmetic.
The continuous global-range proof is given in PROOF_GLOBAL_CIRCUIT_CUT.md;
finite arithmetic checks do not replace that proof.
"""
from fractions import Fraction as Q
import json

f = lambda p, q: -p*p + p*q + q*q
g = lambda p, q: f(p, q) + Q(3, 4)*p - q
points = [(Q(0),Q(1,2)), (Q(3,8),Q(0)), (Q(3,8),Q(5,8)), (Q(1),Q(0))]
weights = [Q(5),Q(-4),Q(-4),Q(3)]
checks = {
    "sum_weights_zero": sum(weights) == 0,
    "sum_weighted_p_zero": sum(w*p for w,(p,q) in zip(weights,points)) == 0,
    "sum_weighted_q_zero": sum(w*q for w,(p,q) in zip(weights,points)) == 0,
    "sum_abs_weights_16": sum(abs(w) for w in weights) == 16,
    "weighted_f_sum_minus_25_8": sum(w*f(p,q) for w,(p,q) in zip(weights,points)) == Q(-25,8),
    "weighted_g_sum_minus_25_8": sum(w*g(p,q) for w,(p,q) in zip(weights,points)) == Q(-25,8),
    "circuit_cut_25_64": 2*abs(sum(w*f(p,q) for w,(p,q) in zip(weights,points)))/sum(abs(w) for w in weights) == Q(25,64),
    "g_max_point_3_8_0": g(Q(3,8),Q(0)) == Q(9,64),
    "g_max_point_3_8_5_8": g(Q(3,8),Q(5,8)) == Q(9,64),
    "g_min_point_0_1_2": g(Q(0),Q(1,2)) == Q(-1,4),
    "g_min_point_1_0": g(Q(1),Q(0)) == Q(-1,4),
    "range_width_25_64": Q(9,64)-Q(-1,4) == Q(25,64),
}
report = {
    "scope": "Exact rational identity checks for global affine-annihilating-circuit bound",
    "status": "PASS" if all(checks.values()) else "FAIL",
    "checks_passed": sum(checks.values()),
    "checks_total": len(checks),
    "checks": checks,
    "boundary": "The script checks exact identities; the continuous range proof is in PROOF_GLOBAL_CIRCUIT_CUT.md.",
    "optimization_status": "Circuit-cut optimum proven as 25/64; underlying infimum J remains unresolved in [25/64, 3/4]."
}
print(json.dumps(report, indent=2))
if not all(checks.values()):
    raise SystemExit(1)
