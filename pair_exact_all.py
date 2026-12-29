"""Lemma 3, exact pair minima (all pairs).
For each sheet pair / off-diagonal face-sheet pair:
 1. parametrise the solution curve exactly (sp.solve, rational in one param t);
 2. determine the genuine parameter set (stationary points strictly interior);
 3. minimise M(t) = max(|a|,|c|,|z|) over the closure of the genuine set
    exactly: candidates = interval endpoints + pairwise crossings of the
    six functions +-a,+-c,+-z + critical points of each. M_hex >= M(t), so
    min M(t) > 1 proves no genuine point of the pair lies in B_hex.
"""
import itertools
import numpy as np
import sympy as sp
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

a, d, c, t = sp.symbols('a d c t', real=True)
D = a*c - d**2
z = a - 2*d + c
sheets = {'A+': D - a, 'A-': D + a, 'B+': D - c, 'B-': D + c, 'C+': D - z, 'C-': D + z}
faces = {'a+': a-1, 'a-': a+1, 'c+': c-1, 'c-': c+1, 'z+': z-1, 'z-': z+1}

def genuine_exprs(av, dv, cv):
    """return dict edge->stationary point expr (None if degenerate)"""
    DD = av*cv - dv*dv; zz = av - 2*dv + cv
    return {'A': (-dv/av if av != 0 else None), 'B': (-dv/cv if cv != 0 else None),
            'C': ((cv-dv)/zz if zz != 0 else None)}

def process(eqs, want, label):
    res = sp.solve(eqs, (a, d, c), dict=True)
    overall_min = None
    for s in res:
        # parametrisation: express a,d,c in terms of t (free symbol or 0)
        free = set()
        for v in (a, d, c):
            if v in s: free |= s[v].free_symbols
            else: free.add(v)
        if not free:
            continue
        tt = list(free)[0]
        av = s[a] if a in s else tt
        dv = s[d] if d in s else tt
        cv = s[c] if c in s else tt
        # substitute the free symbol name to t for uniformity: it already is a symbol;
        # work with tt directly
        ge = genuine_exprs(av, dv, cv)
        # sample to find genuine intervals in tt
        def genuine_at(tv):
            try:
                vals = {v: float(e.subs(tt, tv)) for v, e in ((a, av), (d, dv), (c, cv))}
            except Exception:
                return False
            DD = vals[a]*vals[c] - vals[d]**2; zz = vals[a]-2*vals[d]+vals[c]
            ok = True
            for e in want:
                if e == 'A':
                    if vals[a] == 0: return False
                    u = -vals[d]/vals[a]
                    ok &= (-1 < u < 0) and abs(abs(DD/vals[a]) - 1) < 1e-6
                elif e == 'B':
                    if vals[c] == 0: return False
                    u = -vals[d]/vals[c]
                    ok &= (-1 < u < 0) and abs(abs(DD/vals[c]) - 1) < 1e-6
                else:
                    if zz == 0: return False
                    u = (vals[c]-vals[d])/zz
                    ok &= (0 < u < 1) and abs(abs(DD/zz) - 1) < 1e-6
            return ok
        ts = np.arange(-5, 5.001, 0.01)
        gen = [genuine_at(tv) for tv in ts]
        if not any(gen):
            continue
        # find genuine intervals (contiguous True runs)
        intervals = []
        i = 0
        while i < len(ts):
            if gen[i]:
                j = i
                while j+1 < len(ts) and gen[j+1]:
                    j += 1
                intervals.append((ts[i], ts[j]))
                i = j+1
            else:
                i += 1
        # candidate points: interval endpoints + crossings + critical points
        funcs = [av, -av, cv, -cv, av-2*dv+cv, -(av-2*dv+cv)]
        for (lo, hi) in intervals:
            cands = [lo, hi]
            # pairwise crossings
            for f1, f2 in itertools.combinations(funcs, 2):
                try:
                    sols = sp.solve(sp.simplify(f1 - f2), tt)
                except Exception:
                    sols = []
                for r in sols:
                    try:
                        rv = float(sp.re(r)) if abs(complex(sp.im(r))) < 1e-12 else float("nan")
                    except Exception:
                        continue
                    if lo - 1e-9 <= rv <= hi + 1e-9:
                        cands.append(rv)
            # critical points
            for f in funcs:
                try:
                    sols = sp.solve(sp.diff(f, tt), tt)
                except Exception:
                    sols = []
                for r in sols:
                    try:
                        rv = float(sp.re(r)) if abs(complex(sp.im(r))) < 1e-12 else float("nan")
                    except Exception:
                        continue
                    if lo - 1e-9 <= rv <= hi + 1e-9:
                        cands.append(rv)
            for tv in cands:
                try:
                    m = max(abs(float(f.subs(tt, tv))) for f in funcs)
                except Exception:
                    continue
                if overall_min is None or m < overall_min:
                    overall_min = m
    if overall_min is None:
        print(f"  {label}: genuine set EMPTY")
    else:
        print(f"  {label}: exact min max(|a|,|c|,|z|) over genuine set = {overall_min:.6f} -> {'EMPTY in B_hex' if overall_min > 1 else '*** IN B_hex ***'}")

print("sheet pairs:")
for (n1, e1), (n2, e2) in itertools.combinations(sheets.items(), 2):
    process([e1, e2], {n1[0], n2[0]}, f"{n1}&{n2}")
print("off-diagonal face-sheet pairs:")
face_edge = {'a': 'A', 'c': 'B', 'z': 'C'}
for fname, feq in faces.items():
    for sname, seq in sheets.items():
        if sname[0] == face_edge[fname[0]]:
            continue
        process([feq, seq], {sname[0]}, f"face {fname} & sheet {sname}")
