#!/usr/bin/env python3
import random, time, sympy as s
from sympy import Rational as R, Matrix, gcd

p, q = s.symbols('p q')
f_expr = -p**2 + p*q + q**2

def grid(denoms):
    pts = []
    for d in denoms:
        for a in range(d+1):
            for b in range(d-a+1):
                pts.append((R(a,d), R(b,d)))
    return list(set(pts))

def kernels(pts):
    M = Matrix([[1]*4, [pts[i][0] for i in range(4)], [pts[i][1] for i in range(4)]])
    ns = M.nullspace()
    out = []
    for v in ns:
        dens = [getattr(x,'q',1) for x in v]
        lcm = 1
        for d in dens: lcm = lcm * d // gcd(lcm,d)
        iv = [int(lcm*x) for x in v]
        g = 0
        for x in iv: g = gcd(g, abs(x))
        if g: iv = [x//g for x in iv]
        out.append(iv)
    return out

def cut(pts, ws):
    wsum = sum(w * f_expr.subs({p:x,q:y}) for (x,y),w in zip(pts,ws))
    sabs = sum(abs(w) for w in ws)
    if sabs==0: return None
    return 2*abs(s.simplify(wsum))/sabs

points = grid([8,12,16])
print(f"Pool: {len(points)} points")
best = R(25,64)
best_ex = None
random.seed(42)
t0 = time.time()
N = 20000
for i in range(N):
    combo = random.sample(points, 4)
    for ws in kernels(combo):
        c = cut(combo, ws)
        if c is not None and c > best:
            best = c
            best_ex = (combo, ws, c)
            print(f"NEW BEST {best} at trial {i}")
            print(f"  ws={ws}")
            print(f"  pts={[(float(x),float(y)) for x,y in combo]}")
    if (i+1) % 5000 == 0:
        print(f"  trials {i+1}, best={best}, {time.time()-t0:.1f}s")
print(f"\nFinished {N} random 4-point trials. Best cut = {best}")
if best_ex is None:
    print("No improvement over 25/64 found in random sample.")
else:
    print("Improved example retained.")
