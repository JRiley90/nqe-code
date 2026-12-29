#!/usr/bin/env python3
"""
Systematic search for stronger affine-annihilating circuits
for the open targets (-1,1,1) and (1,1,-1).

f = -p**2 + p*q + q**2   (target (-1,1,1))
We seek points in Δ₂ and integer/rational weights that annihilate
{1, p, q} and maximise 2|Σ w_i f_i| / Σ|w_i|.
"""
import itertools
import sympy as s
from sympy import Rational as R, simplify, Abs
from fractions import Fraction
import time

p, q = s.symbols('p q')
f_expr = -p**2 + p*q + q**2   # for (-1,1,1)

def evaluate_cut(pts, ws, f_expr=f_expr):
    """Return (moments_ok, cut_value) or None if invalid."""
    n = len(pts)
    if n != len(ws):
        return None
    # moments
    m0 = sum(ws)
    m1 = sum(w * x for (x,y), w in zip(pts, ws))
    m2 = sum(w * y for (x,y), w in zip(pts, ws))
    if m0 != 0 or m1 != 0 or m2 != 0:
        return None
    # simplex membership already assumed
    weighted = sum(w * f_expr.subs({p:x, q:y}) for (x,y), w in zip(pts, ws))
    weighted = s.simplify(weighted)
    sabs = sum(abs(w) for w in ws)
    if sabs == 0:
        return None
    cut = 2 * abs(weighted) / sabs
    return cut

def rational_grid(denoms):
    """Generate all rational points (a/d, b/d) with a,b >=0, a+b <= d, d in denoms."""
    pts = set()
    for d in denoms:
        for a in range(d+1):
            for b in range(d-a+1):
                pts.add((R(a,d), R(b,d)))
    return sorted(pts, key=lambda t: (t[0], t[1]))

def search_support_size(max_support=4, denoms=[8,12,16,20,24], weight_range=range(-6,7),
                        target_f=f_expr, known_best=R(25,64)):
    """Brute-force small-support circuits."""
    points = rational_grid(denoms)
    print(f"Grid size: {len(points)} points (denoms {denoms})")
    best = known_best
    best_example = None
    checked = 0
    t0 = time.time()

    # Pre-filter: only consider combinations that can possibly beat known
    # We enumerate combinations of distinct points
    for k in range(3, max_support+1):   # need at least 3 points for 3 moment conditions
        print(f"  Searching support size {k} ...")
        for combo in itertools.combinations(points, k):
            # Try integer weight vectors in weight_range^k, not all zero
            # To keep runtime reasonable we sample a limited weight set
            # and also try the classic alternating patterns
            weight_candidates = list(itertools.product(weight_range, repeat=k))
            # prioritise small L1 weights
            weight_candidates.sort(key=lambda w: sum(abs(x) for x in w))
            for ws in weight_candidates[:8000]:   # hard cap per combination
                if all(w == 0 for w in ws):
                    continue
                cut = evaluate_cut(combo, ws, target_f)
                checked += 1
                if cut is not None and cut > best + R(1,10000):
                    best = cut
                    best_example = (combo, ws, cut)
                    print(f"    NEW BEST {best}  pts={combo}  ws={ws}")
                if checked % 200000 == 0:
                    print(f"    ... checked {checked}  current best {best}  elapsed {time.time()-t0:.1f}s")
            # early exit if we already have a very strong cut
            if best >= R(1,2):
                break
        if best >= R(1,2):
            break
    return best, best_example, checked

if __name__ == "__main__":
    print("=== Searching stronger circuits for f = -p² + pq + q² ===")
    print("Known best: 25/64 ≈ 0.390625")
    best, example, n = search_support_size(
        max_support=4,
        denoms=[8,12,16,20],
        weight_range=range(-5,6),
        known_best=R(25,64)
    )
    print("\n=== Result ===")
    print(f"Best cut found: {best}")
    print(f"Combinations examined (approx): {n}")
    if example:
        pts, ws, cut = example
        print(f"Example: pts={pts}")
        print(f"         ws={ws}")
        print(f"         cut={cut}")
    else:
        print("No improvement over 25/64 found in the searched class.")
