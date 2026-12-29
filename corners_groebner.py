"""Lemma 2: exact (Groebner) enumeration of 3-active corners of B_hex.
Variables a,d,c. D = a*c - d^2, z = a - 2d + c.
12 signed constraints:
  faces: a=1, a=-1, c=1, c=-1, z=1, z=-1
  sheets: D=a, D=-a, D=c, D=-c, D=z, D=-z
Enumerate all C(12,3)=220 triples, solve exactly, keep real solutions with
M_hex <= 1 (all face values and all interior stationary values <= 1 in abs).
Classify genuine activity: face active if |value|=1; sheet active only if the
stationary point lies strictly inside its edge (else it is endpoint-degenerate
and the sheet equation coincides with a face value).
Output: JSON list of distinct corners with coordinates (exact), active sets,
M_cube, M_hex, and LP R_hex (N=32, evidence only).
"""
import itertools, json
import sympy as sp
from fractions import Fraction

a, d, c = sp.symbols('a d c')
D = a*c - d**2
z = a - 2*d + c

CONSTRAINTS = [
    ('a=1', a-1), ('a=-1', a+1),
    ('c=1', c-1), ('c=-1', c+1),
    ('z=1', z-1), ('z=-1', z+1),
    ('D=a', D-a), ('D=-a', D+a),
    ('D=c', D-c), ('D=-c', D+c),
    ('D=z', D-z), ('D=-z', D+z),
]

def M_hex_num(av, dv, cv):
    zz = av - 2*dv + cv
    DD = av*cv - dv*dv
    cand = [abs(av), abs(cv), abs(zz)]
    if av != 0:
        u = -dv/av
        if -1 < u < 0: cand.append(abs(DD/av))
    if cv != 0:
        v = -dv/cv
        if -1 < v < 0: cand.append(abs(DD/cv))
    if zz != 0:
        u = (cv-dv)/zz
        if 0 < u < 1: cand.append(abs(DD/zz))
    return max(cand)

def sheet_active(av, dv, cv, which):
    DD = av*cv - dv*dv
    zz = av - 2*dv + cv
    if which == 'A':
        if av == 0: return False
        u = -dv/av
        return -1 < u < 0 and abs(abs(DD/av) - 1) < 1e-9
    if which == 'B':
        if cv == 0: return False
        v = -dv/cv
        return -1 < v < 0 and abs(abs(DD/cv) - 1) < 1e-9
    if which == 'C':
        if zz == 0: return False
        u = (cv-dv)/zz
        return 0 < u < 1 and abs(abs(DD/zz) - 1) < 1e-9

sols = {}  # key: rounded tuple -> dict
for combo in itertools.combinations(range(12), 3):
    names = [CONSTRAINTS[i][0] for i in combo]
    eqs = [CONSTRAINTS[i][1] for i in combo]
    try:
        res = sp.solve(eqs, (a, d, c), dict=True)
    except Exception as e:
        print('SOLVE FAIL', names, e)
        continue
    for s in res:
        vals = []
        ok = True
        for v in (a, d, c):
            x = sp.simplify(s[v])
            if not x.is_real:
                ok = False; break
            vals.append(x)
        if not ok:
            continue
        av, dv, cv = [float(x) for x in vals]
        if max(abs(av), abs(cv), abs(av-2*dv+cv)) > 1 + 1e-9:
            continue
        mh = M_hex_num(av, dv, cv)
        if mh > 1 + 1e-9:
            continue
        key = (round(av, 9), round(dv, 9), round(cv, 9))
        if key not in sols:
            sols[key] = {'exact': [str(x) for x in vals],
                         'float': [av, dv, cv],
                         'M_hex': mh,
                         'M_cube': max(abs(av), abs(cv), abs(av-2*dv+cv)),
                         'found_by': [names]}
        else:
            sols[key]['found_by'].append(names)

print(f"distinct corners (M_hex<=1): {len(sols)}")
# classify genuine activity for each
for key, s in sorted(sols.items(), key=lambda kv: -kv[1]['M_cube']):
    av, dv, cv = s['float']
    zz = av - 2*dv + cv
    DD = av*cv - dv*dv
    act = []
    if abs(abs(av)-1) < 1e-9: act.append('a=%+d' % (1 if av > 0 else -1))
    if abs(abs(cv)-1) < 1e-9: act.append('c=%+d' % (1 if cv > 0 else -1))
    if abs(abs(zz)-1) < 1e-9: act.append('z=%+d' % (1 if zz > 0 else -1))
    for wh, eq in [('A', DD-av), ('A', DD+av), ('B', DD-cv), ('B', DD+cv), ('C', DD-zz), ('C', DD+zz)]:
        if abs(eq) < 1e-9 and sheet_active(av, dv, cv, wh):
            act.append(f'sheet{wh}({eq:+.0f})')
    s['genuinely_active'] = act
    s['n_active'] = len(act)

with open('corners_exact.json', 'w') as f:
    json.dump({str(k): v for k, v in sols.items()}, f, indent=1, default=str)
for key, s in sorted(sols.items(), key=lambda kv: kv[1]['float']):
    print(f"{s['exact']} Mhex={s['M_hex']:.6f} Mcube={s['M_cube']:.4f} active={s['genuinely_active']}")
