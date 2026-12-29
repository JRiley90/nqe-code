#!/usr/bin/env python3
"""
NQE Canonical Rank-One Constructors and Affine Circuits
Exact rational arithmetic over Q (SymPy).
Implements the constructive upper bound U = (|α|+|β|+|γ|)/4
and the elementary + improved lower-bound circuits of Section 51.5.
"""
import sympy as s
from sympy import Matrix, Rational, expand

R = Rational
p, q = s.symbols('p q')

def outer(a):
    a = Matrix(a)
    return a * a.T

def quad(v, M):
    v = Matrix(v)
    return expand((v.T * M * v)[0])

v = Matrix([1, p, q])
v0 = Matrix([1, p, q, p**2, p*q, q**2])

# ---------- Rank-one basis certificates ----------
def basis_p2():
    """Certificate for f = p² giving J = 1/4."""
    PhiP = expand(p * quad(v, outer([-1, 1, 0])) +
                  q * quad(v, outer([0, 1, 0])) +
                  (1 - p - q) * quad(v, outer([0, 1, 0])))
    PhiQ = quad(v0, outer([-R(1, 2), 1, 0, 0, 0, 0]))
    return PhiP, PhiQ, (0, -R(1, 4), -1, 0), R(1, 4)

def basis_q2():
    """Certificate for f = q² giving J = 1/4."""
    PhiP = expand(p * quad(v, outer([0, 0, 1])) +
                  q * quad(v, outer([-1, 0, 1])) +
                  (1 - p - q) * quad(v, outer([0, 0, 1])))
    PhiQ = quad(v0, outer([-R(1, 2), 0, 1, 0, 0, 0]))
    return PhiP, PhiQ, (0, -R(1, 4), 0, -1), R(1, 4)

def basis_pq():
    """Certificate for f = pq giving J = 1/4."""
    A = outer([-R(1, 2), 1, 0])
    B = outer([0, 1, 0])
    C = outer([-1, 1, 0])
    PhiP = expand(p * quad(v, A) + q * quad(v, A) + (1 - p - q) * quad(v, B))
    PhiQ = expand(p * quad(v, C) + q * quad(v, B) + (1 - p - q) * quad(v, A))
    return PhiP, PhiQ, (0, -R(1, 4), -R(1, 4), -R(1, 4)), R(1, 4)

def constructive_upper_bound(alpha, beta, gamma):
    """Return the constructive U = (|α| + |β| + |γ|)/4."""
    return (abs(R(alpha)) + abs(R(beta)) + abs(R(gamma))) / 4

# ---------- Affine-annihilating circuits ----------
CIRCUITS = {
    "alpha": {
        "pts": [(0, 0), (R(1, 2), 0), (1, 0)],
        "ws": [1, -2, 1],
        "f": p**2,
        "expected": R(1, 4)
    },
    "gamma": {
        "pts": [(0, 0), (0, R(1, 2)), (0, 1)],
        "ws": [1, -2, 1],
        "f": q**2,
        "expected": R(1, 4)
    },
    "alpha_minus_beta_plus_gamma": {
        "pts": [(1, 0), (R(1, 2), R(1, 2)), (0, 1)],
        "ws": [1, -2, 1],
        "f": p**2 - p*q + q**2,
        "expected": R(3, 4)   # for the specific coefficient combination
    },
    "beta": {
        "pts": [(0, 0), (R(1, 2), 0), (0, R(1, 2)), (R(1, 2), R(1, 2))],
        "ws": [1, -1, -1, 1],
        "f": p*q,
        "expected": R(1, 8)
    },
    "minus_plus_plus": {  # (−1,1,1)
        "pts": [(0, R(1, 2)), (R(3, 8), 0), (R(3, 8), R(5, 8)), (1, 0)],
        "ws": [5, -4, -4, 3],
        "f": -p**2 + p*q + q**2,
        "expected": R(25, 64)
    },
    "plus_plus_minus": {  # (1,1,−1)
        "pts": [(0, R(3, 8)), (0, 1), (R(1, 2), 0), (R(5, 8), R(3, 8))],
        "ws": [4, -3, -5, 4],
        "f": p**2 + p*q - q**2,
        "expected": R(25, 64)
    },
}

def evaluate_circuit(name):
    c = CIRCUITS[name]
    pts, ws, f = c["pts"], c["ws"], c["f"]
    moments = [
        sum(ws),
        sum(w * x for (x, y), w in zip(pts, ws)),
        sum(w * y for (x, y), w in zip(pts, ws))
    ]
    assert moments == [0, 0, 0], f"{name} moments {moments}"
    assert all(x >= 0 and y >= 0 and x + y <= 1 for x, y in pts)
    weighted = expand(sum(w * f.subs({p: x, q: y}) for (x, y), w in zip(pts, ws)))
    cut = 2 * abs(weighted) / sum(abs(w) for w in ws)
    assert cut == c["expected"], (name, weighted, cut, c["expected"])
    return {"moments": moments, "weighted_sum": weighted, "cut": cut, "pass": True}

def general_L(alpha, beta, gamma):
    a, b, g = R(alpha), R(beta), R(gamma)
    return max(abs(a)/4, abs(g)/4, abs(a - b + g)/4, abs(b)/8)

if __name__ == "__main__":
    print("=== Rank-one bases ===")
    for name, fn in [("p²", basis_p2), ("q²", basis_q2), ("pq", basis_pq)]:
        PhiP, PhiQ, mult, J = fn()
        print(f"  {name}: J = {J}, residuals zero: {expand(PhiP + PhiQ - J) == 0}")
    print("\n=== Circuits ===")
    for name in CIRCUITS:
        r = evaluate_circuit(name)
        print(f"  {name}: cut = {r['cut']}  PASS")
    print("\n=== Generic L/U examples ===")
    for trip in [(1,1,1), (-1,1,1), (1,1,-1), (2,-1,3)]:
        print(f"  {trip}: L = {general_L(*trip)}, U = {constructive_upper_bound(*trip)}")
