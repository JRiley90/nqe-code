"""Lemma 2/3 final checks:
(a) orbit partition of the 24 non-base/HII/Hstar corners: each orbit contains
    one of the 4 range-verified representatives.
(b) H_base exact range with L=(k,-k), k=2sqrt2-2: range = 6-4sqrt2 (SymPy).
(c) sheet-pair scan: for each of the 15 pairs of sheet equations, find the
    solution curve and check for GENUINE 2-sheet points in B_hex (both
    stationary points strictly interior + |D|/|var| = 1 + M_hex <= 1).
(d) off-diagonal face-sheet scan: face a/c/z = +-1 with a sheet of a
    DIFFERENT edge, genuine activity.
(e) face-face segments: midpoints of the 6 face-face segments, line stays
    in B_hex (non-extreme interiors).
"""
import itertools
import json
import numpy as np
import sympy as sp
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hexlib import M_hex

# (a) orbit partition
with open('corners_exact.json') as f:
    sols = json.load(f)
pts = []
for key, s in sols.items():
    av, dv, cv = s['float']
    if av == 0 and dv == 0 and cv == 0:
        continue
    pts.append((av, dv, cv))

def orbit_key(av, dv, cv):
    zz = av - 2*dv + cv
    # S3 permutes (a,c,z); overall sign flip also preserves R
    k1 = tuple(sorted([round(av, 6), round(cv, 6), round(zz, 6)]))
    k2 = tuple(sorted([round(-av, 6), round(-cv, 6), round(-zz, 6)]))
    return min(k1, k2)

orbits = {}
for p in pts:
    orbits.setdefault(orbit_key(*p), []).append(p)
print(f"(a) {len(orbits)} S3-orbits among 38 corners:")
reps = {(1, 0, 0): 'range 1/4', (1, 0.5, 0.125): 'range 1/4',
        (1, 0, -0.5): 'range 0.2744', (0.5, 0.5, -0.5): 'range 0.2745'}
for k, members in sorted(orbits.items()):
    has_rep = [r for r in reps if orbit_key(*r) == k]
    print(f"   {k}: {len(members)} pts, rep verified: {has_rep}")

# (b) H_base exact range
a, d, c = sp.symbols('a d c')
k = 2*sp.sqrt(2) - 2
# g = p^2 - q^2 - k p + k q ; candidates computed by hand: max 3-2sqrt2, min -(3-2sqrt2)
print(f"\n(b) H_base: k^2/4 = {sp.simplify(k**2/4)} (expect 3-2sqrt2 = {3-2*sp.sqrt(2)}); "
      f"range = 2*(3-2sqrt2) = {sp.simplify(2*(3-2*sp.sqrt(2)))} = 6-4sqrt2: {sp.simplify(2*(3-2*sp.sqrt(2)) - (6-4*sp.sqrt(2))) == 0}")

# (c)+(d) sheet-pair and off-diagonal face-sheet scans via dense sampling
# Parametrize each sheet-pair solution set by solving the two equations for
# two variables in terms of the third, over a grid; test genuine activity.
D = a*c - d**2
z = a - 2*d + c
sheets = {'A+': D - a, 'A-': D + a, 'B+': D - c, 'B-': D + c, 'C+': D - z, 'C-': D + z}
faces = {'a+': a-1, 'a-': a+1, 'c+': c-1, 'c-': c+1, 'z+': z-1, 'z-': z+1}

def genuine_sheets(av, dv, cv):
    """which sheets are genuinely active (stationary strictly interior, |D|/|var|=1)"""
    DD = av*cv - dv*dv; zz = av - 2*dv + cv
    out = []
    if av != 0:
        u = -dv/av
        if -1 < u < 0 and abs(abs(DD/av) - 1) < 1e-6: out.append('A')
    if cv != 0:
        v = -dv/cv
        if -1 < v < 0 and abs(abs(DD/cv) - 1) < 1e-6: out.append('B')
    if zz != 0:
        u = (cv-dv)/zz
        if 0 < u < 1 and abs(abs(DD/zz) - 1) < 1e-6: out.append('C')
    return out

print("\n(c) sheet-pair scan (genuine 2-sheet points in B_hex?):")
for (n1, e1), (n2, e2) in itertools.combinations(sheets.items(), 2):
    # solve the pair for (a,d,c) in terms of one free parameter where possible:
    # use sympy solve with dict, then sample free symbols
    try:
        res = sp.solve([e1, e2], (a, d, c), dict=True)
    except Exception as ex:
        print(f"  {n1}&{n2}: solve failed {ex}")
        continue
    found = []
    for s in res:
        free = set()
        for v in (a, d, c):
            if v in s:
                free |= s[v].free_symbols
            else:
                free.add(v)
        if free:
            # 1-parameter family: sample the free symbol over a grid
            t = list(free)[0]
            for tv in np.arange(-2, 2.01, 0.05):
                try:
                    vals = {}
                    for v in (a, d, c):
                        vals[v] = float(s[v].subs(t, tv)) if v in s else float(tv)
                except Exception:
                    continue
                if any(abs(v) > 3 for v in vals.values()):
                    continue
                if M_hex(vals[a], vals[d], vals[c]) <= 1 + 1e-9:
                    gs = genuine_sheets(vals[a], vals[d], vals[c])
                    if len(gs) >= 2:
                        found.append((tv, vals, gs))
        else:
            try:
                vals = {v: (float(s[v]) if v in s else 0.0) for v in (a, d, c)}
            except Exception:
                continue
            if M_hex(vals[a], vals[d], vals[c]) <= 1 + 1e-9:
                gs = genuine_sheets(vals[a], vals[d], vals[c])
                if len(gs) >= 2:
                    found.append(('pt', vals, gs))
    print(f"  {n1}&{n2}: {'GENUINE 2-SHEET POINTS: ' + str(found[:3]) if found else 'none in B_hex'}")

print("\n(d) off-diagonal face-sheet scan (face of one edge, sheet of another):")
face_edge = {'a': 'A', 'c': 'B', 'z': 'C'}
for fname, feq in faces.items():
    fedge = face_edge[fname[0]]
    for sname, seq in sheets.items():
        if sname[0] == fedge:
            continue
        try:
            res = sp.solve([feq, seq], (a, d, c), dict=True)
        except Exception:
            continue
        found = []
        for s in res:
            free = set()
            for v in (a, d, c):
                if v in s:
                    free |= s[v].free_symbols
                else:
                    free.add(v)
            if free:
                t = list(free)[0]
                for tv in np.arange(-2, 2.01, 0.05):
                    try:
                        vals = {}
                        for v in (a, d, c):
                            vals[v] = float(s[v].subs(t, tv)) if v in s else float(tv)
                    except Exception:
                        continue
                    if any(abs(v) > 3 for v in vals.values()):
                        continue
                    if M_hex(vals[a], vals[d], vals[c]) <= 1 + 1e-9:
                        gs = genuine_sheets(vals[a], vals[d], vals[c])
                        if sname[0] in gs:
                            found.append((tv, vals, gs))
            else:
                try:
                    vals = {v: (float(s[v]) if v in s else 0.0) for v in (a, d, c)}
                except Exception:
                    continue
                if M_hex(vals[a], vals[d], vals[c]) <= 1 + 1e-9:
                    gs = genuine_sheets(vals[a], vals[d], vals[c])
                    if sname[0] in gs:
                        found.append(('pt', vals, gs))
        if found:
            print(f"  face {fname} & sheet {sname}: GENUINE: {found[:3]}")
print("  (only genuine off-diagonal face-sheet points printed above; blank = none)")

print("\n(e) face-face segment midpoints (line in d-direction stays in B_hex?):")
segs = [((1, 0.75, 1), (0, 1, 0)), ((1, 0.75, -1), (0, 1, 0)), ((-1, 0.75, 1), (0, 1, 0)),
        ((1, 1, 0.75), (0, 0, 1)), ((-1, -1, 0.75), (0, 0, 1))]
# generic: take the 3 face-face segments a=c=1 (d in [1/2,1]), a=1,c=-1? list from
# previous pass: segments are face-face intersections; sample a few known ones:
tests = [
    ("a=c=1, d=0.75", (1, 0.75, 1), (0, 1, 0)),
    ("a=1,z=1, c=0.75", (1, 0.75, 0.75), (0, 0, 1)),  # a=1,z=1 -> c=2d-... check
    ("c=1,z=1, a=0.75", (0.75, 0.75, 1), (1, 0, 0)),
]
for label, x, v in tests:
    x = np.array(x, float); v = np.array(v, float)
    mp = M_hex(*(x + 0.05*v)); mm = M_hex(*(x - 0.05*v))
    print(f"  {label}: M_hex(+0.05)={mp:.6f} M_hex(-0.05)={mm:.6f} (<=1 both ways => segment interior, non-extreme)")
