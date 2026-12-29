#!/usr/bin/env python3
"""
NQE Canonical Core Verification (one-command target)
Exact-rational audit of Section 51.5 circuits + rank-one bases.
No external archive files required.
"""
import json, hashlib
from pathlib import Path
import sympy as s

p, q = s.symbols('p q')
R = s.Rational

def outer(a):
    a = s.Matrix(a)
    return a * a.T

def quad(v, M):
    v = s.Matrix(v)
    return s.expand((v.T * M * v)[0])

results = {}
circuits = [
    ('alpha', [(0,0),(R(1,2),0),(1,0)], [1,-2,1], p**2, R(1,4)),
    ('gamma', [(0,0),(0,R(1,2)),(0,1)], [1,-2,1], q**2, R(1,4)),
    ('alpha_minus_beta_plus_gamma', [(1,0),(R(1,2),R(1,2)),(0,1)], [1,-2,1], p**2-p*q+q**2, R(3,4)),
    ('beta', [(0,0),(R(1,2),0),(0,R(1,2)),(R(1,2),R(1,2))], [1,-1,-1,1], p*q, R(1,8)),
    ('minus_plus_plus', [(0,R(1,2)),(R(3,8),0),(R(3,8),R(5,8)),(1,0)], [5,-4,-4,3], -p**2+p*q+q**2, R(25,64)),
    ('plus_plus_minus', [(0,R(3,8)),(0,1),(R(1,2),0),(R(5,8),R(3,8))], [4,-3,-5,4], p**2+p*q-q**2, R(25,64)),
]
for name, pts, ws, f, expected in circuits:
    moments = [sum(ws), sum(w*x for (x,y),w in zip(pts,ws)), sum(w*y for (x,y),w in zip(pts,ws))]
    assert moments == [0,0,0], (name, moments)
    assert all(x >= 0 and y >= 0 and x+y <= 1 for x,y in pts), name
    weighted = s.expand(sum(w*f.subs({p:x,q:y}) for (x,y),w in zip(pts,ws)))
    cut = 2*abs(weighted)/sum(abs(w) for w in ws)
    assert cut == expected, (name, weighted, cut, expected)
    results[name] = {'moments': [str(x) for x in moments], 'weighted_sum': str(weighted),
                     'sum_abs_weights': sum(abs(w) for w in ws), 'cut': str(cut), 'pass': True}

v = s.Matrix([1,p,q]); v0 = s.Matrix([1,p,q,p**2,p*q,q**2])
# p²
PhiP = s.expand(p*quad(v,outer([-1,1,0])) + q*quad(v,outer([0,1,0])) + (1-p-q)*quad(v,outer([0,1,0])))
PhiQ = quad(v0, outer([-R(1,2),1,0,0,0,0]))
assert s.expand(PhiP-(p-p**2)) == 0 and s.expand(PhiQ-(p-R(1,2))**2) == 0
assert s.expand(PhiP + PhiQ) == R(1,4)
results['basis_p2'] = {'J':'1/4','pass':True}
# q²
PhiP = s.expand(p*quad(v,outer([0,0,1])) + q*quad(v,outer([-1,0,1])) + (1-p-q)*quad(v,outer([0,0,1])))
PhiQ = quad(v0, outer([-R(1,2),0,1,0,0,0]))
assert s.expand(PhiP-(q-q**2)) == 0 and s.expand(PhiQ-(q-R(1,2))**2) == 0
assert s.expand(PhiP + PhiQ) == R(1,4)
results['basis_q2'] = {'J':'1/4','pass':True}
# pq
A=outer([-R(1,2),1,0]); B=outer([0,1,0]); C=outer([-1,1,0])
PhiP=s.expand(p*quad(v,A)+q*quad(v,A)+(1-p-q)*quad(v,B))
PhiQ=s.expand(p*quad(v,C)+q*quad(v,B)+(1-p-q)*quad(v,A))
assert s.expand(PhiP-(-p*q+(p+q)/4)) == 0
assert s.expand(PhiQ-(p*q-(p+q)/4+R(1,4))) == 0
assert s.expand(PhiP + PhiQ) == R(1,4)
results['basis_pq'] = {'J':'1/4','pass':True}

results['scope'] = {
    'declaration': 'Pure canonical ansatz; historical R0 abandoned for this line',
    'all_circuits_and_bases': 'PASS',
    'pass': True
}
script = Path(__file__)
results['checker_sha256'] = hashlib.sha256(script.read_bytes()).hexdigest()
report = {'audit_name': 'NQE Canonical Core exact-rational verification', 'result': 'PASS', 'checks': results}
out = Path(__file__).parent / 'NQE_CORE_VERIFICATION_REPORT.json'
out.write_text(json.dumps(report, indent=2, ensure_ascii=False) + '\n')
print(json.dumps(report, indent=2, ensure_ascii=False))
print("\n=== ALL CHECKS PASSED ===")
