"""Lemma 3, corrected: classify corners by GENUINE activity only.
Genuine active constraints at x:
 - faces |a|,|c|,|z| = 1;
 - sheet A iff |D|/|a|=1 AND u*=-d/a in (-1,0) strictly;
 - sheet B iff |D|/|c|=1 AND v*=-d/c in (-1,0) strictly;
 - sheet C iff |D|/|z|=1 AND u*=(c-d)/z in (0,1) strictly;
 - wholly-active edge (edge function constant +-1 on the whole edge).
Endpoint-degenerate sheets (stationary point at an edge endpoint, or outside
the edge) are NOT genuine constraints: their equations coincide with face
values, but they do not bind M_hex near x to first order. Their second-order
envelope effect is tested numerically below (M_hex along candidate segments).
For each corner: genuine rank, T_genuine, and a numeric segment search:
sample directions v in T_genuine; report whether M_hex(x +- t v) <= 1+1e-9
for t=0.01 (a witnessed segment => NON-extreme), or every sampled direction
leaves in at least one sign (consistent with extreme).
"""
import json
import numpy as np
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hexlib import M_hex

def genuine(av, dv, cv):
    zz = av - 2*dv + cv; DD = av*cv - dv*dv
    out = []  # (name, grad)
    if abs(abs(av) - 1) < 1e-9: out.append(('face a', np.array([1., 0, 0])))
    if abs(abs(cv) - 1) < 1e-9: out.append(('face c', np.array([0., 0, 1])))
    if abs(abs(zz) - 1) < 1e-9: out.append(('face z', np.array([1., -2, 1])))
    if av != 0:
        u = -dv/av
        if -1 < u < 0 and abs(abs(DD/av) - 1) < 1e-9:
            out.append(('sheet A', np.array([cv - np.sign(DD/av), -2*dv, av])))
    if cv != 0:
        v = -dv/cv
        if -1 < v < 0 and abs(abs(DD/cv) - 1) < 1e-9:
            out.append(('sheet B', np.array([cv, -2*dv, av - np.sign(DD/cv)])))
    if zz != 0:
        u = (cv-dv)/zz
        if 0 < u < 1 and abs(abs(DD/zz) - 1) < 1e-9:
            out.append(('sheet C', np.array([cv - np.sign(DD/zz), -2*dv + 2*np.sign(DD/zz), av - np.sign(DD/zz)])))
    return out

def whole_edges(av, dv, cv):
    out = []
    if abs(av) < 1e-9 and abs(dv) < 1e-9 and abs(cv) > 0.99: out.append('A')
    if abs(cv) < 1e-9 and abs(dv) < 1e-9 and abs(av) > 0.99: out.append('B')
    if abs(av - 2*dv + cv) < 1e-9 and abs(dv - cv) < 1e-9 and abs(cv) > 0.99: out.append('C')
    return out

with open('corners_exact.json') as f:
    sols = json.load(f)
print("corner | genuine active | rank | whole edge | segment test")
n_seg = n_noseg = 0
for key, s in sorted(sols.items()):
    av, dv, cv = s['float']
    if av == 0 and dv == 0 and cv == 0:
        continue
    g = genuine(av, dv, cv)
    G = np.array([gg for _, gg in g]) if g else np.zeros((0, 3))
    rank = int(np.linalg.matrix_rank(G)) if len(G) else 0
    wh = whole_edges(av, dv, cv)
    # tangent space basis
    if rank == 3:
        seg = 'n/a (T=0)'
        n_noseg += 1
    elif wh:
        seg = 'n/a (whole edge: normals span R^3)'
        n_noseg += 1
    else:
        # basis for null space of G
        if rank == 0:
            basis = np.eye(3)
        else:
            _, _, Vt = np.linalg.svd(G)
            basis = Vt[rank:].T  # columns span T
        found = None
        # sample directions in T
        rng = np.random.default_rng(1)
        for _ in range(400):
            coef = rng.normal(size=basis.shape[1])
            v = basis @ coef
            v = v/np.linalg.norm(v)
            mp = M_hex(av + 0.01*v[0], dv + 0.01*v[1], cv + 0.01*v[2])
            mm = M_hex(av - 0.01*v[0], dv - 0.01*v[1], cv - 0.01*v[2])
            if mp <= 1 + 1e-9 and mm <= 1 + 1e-9:
                found = v
                break
        if found is not None:
            seg = f'SEGMENT found dir={np.round(found, 3)} -> NON-extreme'
            n_seg += 1
        else:
            seg = 'no segment in 400 sampled dirs -> extreme (consistent)'
            n_noseg += 1
    print(f"({av:5.2f},{dv:5.2f},{cv:5.2f}) {[n for n, _ in g]} rank={rank} whole={wh} :: {seg}")
print(f"\nsegment found (non-extreme): {n_seg}; no segment (extreme): {n_noseg}")
