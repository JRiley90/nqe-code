#!/usr/bin/env python3
"""Fast targeted search: denoms 8+12 only, report progress, stop after reasonable time."""
import itertools, time, sympy as s
from sympy import Rational as R, Matrix, gcd

p, q = s.symbols('p q')
f_expr = -p**2 + p*q + q**2

def grid(denoms):
    pts = set()
    for d in denoms:
        for a in range(d+1):
            for b in range(d-a+1):
                pts.add((R(a,d), R(b,d)))
    return sorted(pts, key=lambda t: (float(t[0]), float(t[1])))

def kernels(pts):
    M = Matrix([[1]*4,
                [pts[i][0] for i in range(4)],
                [pts[i][1] for i in range(4)]])
    ns = M.nullspace()
    out = []
    for v in ns:
        dens = [x.q if hasattr(x,'q') else 1 for x in v]
        lcm = 1
        for d in dens: lcm = lcm * d // gcd(lcm, d)
        iv = [int(lcm * x) for x in v]
        g = abs(iv[0])
        for x in iv[1:]: g = gcd(g, abs(x))
        if g: iv = [x//g for x in iv]
        out.append(iv)
        out.append([-x for x in iv])
    return out

def cut(pts, ws):
    wsum = sum(w * f_expr.subs({p:x,q:y}) for (x,y),w in zip(pts,ws))
    sabs = sum(abs(w) for w in ws)
    if sabs == 0: return None
    return 2 * abs(s.simplify(wsum)) / sabs

points = grid([8,12])
print(f"Points: {len(points)}")
best = R(25,64)
best_ex = None
checked = 0
t0 = time.time()
limit = 30000
for combo in itertools.combinations(points, 4):
    checked += 1
    for ws in kernels(combo):
        c = cut(combo, ws)
        if c is not None and c > best:
            best = c
            best_ex = (combo, ws, c)
            print(f"NEW {best}  ws={ws}  pts={[ (float(x),float(y)) for x,y in combo ]}")
    if checked % 5000 == 0:
        print(f"  {checked} combos, best={best}, {time.time()-t0:.1f}s")
    if checked >= limit:
        break
print(f"\nDone. Best={best}, examined={checked}")
if best_ex:
    print("Example:", best_ex[1], [ (float(x),float(y)) for x,y in best_ex[0] ])
else:
    print("No improvement over 25/64 in this slice.")
