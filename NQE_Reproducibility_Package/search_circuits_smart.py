#!/usr/bin/env python3
"""
Smarter circuit search for f = -p² + pq + q².
For support size 4: choose 4 distinct rational points, solve the 3×4
homogeneous system for integer kernel vectors, evaluate the cut.
"""
import itertools
import sympy as s
from sympy import Rational as R, Matrix, gcd, ZZ
from math import comb
import time

p, q = s.symbols('p q')
f_expr = -p**2 + p*q + q**2

def rational_grid(denoms):
    pts = []
    for d in denoms:
        for a in range(d+1):
            for b in range(d - a + 1):
                pts.append((R(a, d), R(b, d)))
    # unique
    return sorted(set(pts), key=lambda t: (float(t[0]), float(t[1])))

def integer_kernel_4(pts):
    """Return a basis for the integer nullspace of the 3×4 moment matrix."""
    # rows: [1,1,1,1], [x1,x2,x3,x4], [y1,y2,y3,y4]
    M = Matrix([
        [1, 1, 1, 1],
        [pts[0][0], pts[1][0], pts[2][0], pts[3][0]],
        [pts[0][1], pts[1][1], pts[2][1], pts[3][1]],
    ])
    # Compute nullspace over Q then clear denominators
    ns = M.nullspace()
    if not ns:
        return []
    # Take the first (and usually only) basis vector, clear dens
    v = ns[0]
    dens = [x.q if hasattr(x, 'q') else 1 for x in v]
    lcm = 1
    for d in dens:
        lcm = lcm * d // gcd(lcm, d)
    iv = [int(lcm * x) for x in v]
    # Also return multiples and the negative
    return [iv, [-x for x in iv]]

def cut_from_weights(pts, ws):
    weighted = sum(w * f_expr.subs({p:x, q:y}) for (x,y), w in zip(pts, ws))
    weighted = s.simplify(weighted)
    sabs = sum(abs(w) for w in ws)
    if sabs == 0:
        return None
    return 2 * abs(weighted) / sabs

def search(denoms=[8,12,16,20], max_combos=50000):
    points = rational_grid(denoms)
    print(f"Grid: {len(points)} points")
    best = R(25, 64)
    best_ex = None
    checked = 0
    t0 = time.time()
    # Enumerate 4-point combinations
    for combo in itertools.combinations(points, 4):
        checked += 1
        kernels = integer_kernel_4(combo)
        for ws in kernels:
            if all(w == 0 for w in ws):
                continue
            # Scale down by gcd
            g = abs(ws[0])
            for w in ws[1:]:
                g = gcd(g, abs(w))
            if g > 1:
                ws = [w // g for w in ws]
            c = cut_from_weights(combo, ws)
            if c is not None and c > best:
                best = c
                best_ex = (combo, ws, c)
                print(f"NEW BEST {best}  pts={[(float(x),float(y)) for x,y in combo]}  ws={ws}")
        if checked % 20000 == 0:
            print(f"  checked {checked} combos, best={best}, elapsed {time.time()-t0:.1f}s")
        if checked >= max_combos:
            break
    return best, best_ex, checked

if __name__ == "__main__":
    print("=== Smart 4-point circuit search for (-1,1,1) ===")
    print("Known best: 25/64")
    best, ex, n = search(denoms=[8,12,16], max_combos=80000)
    print("\n=== Final ===")
    print(f"Best cut: {best}")
    print(f"Combos examined: {n}")
    if ex:
        pts, ws, c = ex
        print(f"pts = {pts}")
        print(f"ws  = {ws}")
        print(f"cut = {c}")
    else:
        print("No improvement found.")
