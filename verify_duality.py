"""Verification V1 (25 Nov 2026): duality counterexample, independent checks.

Part A: exact (sympy) dual certificate for E(T) of the tent pair.
Part B: independent computation of D/2 via scalar projections:
  sup_{P,Q} ||E_P[T]-E_Q[T]|| = max_{||u||=1} sup_{P,Q} <u, E_P[T]-E_Q[T]>
  and for fixed u, (1/2) sup_{P,Q} <u,...> = E(u.T) (scalar Chebyshev),
  computed by LP on the 6 breakpoint values (exact for PL T).
Part C: generic exact vertex enumeration of max_{P,Q} ||E_P[T]-E_Q[T]||
  for the Euclidean and l1 norms, printing the attaining (p,q).
Part D: direct evaluation of the attaining pairs and of the l1 upper-bound A.
"""
import math
from fractions import Fraction
from itertools import combinations

import numpy as np
import sympy as sp
from scipy.optimize import linprog

V = np.array([[1., 0., 0.], [0., 1., 0.], [0., 0., 1.],
              [.5, .5, 0.], [.5, 0., .5], [0., .5, .5]])
T = np.array([[0., 0.], [0., 0.], [0., 0.],
              [1., 0.], [0., 1.], [0., 0.]])
names = ["e1", "e2", "e3", "m12", "m13", "m23"]

print("=== A. Exact dual certificate (sympy, Q(sqrt(17),sqrt(2))) ===")
s = (-1 + sp.sqrt(17)) / 8
u = (2 - s) / 3
v = -s / 3
r = sp.sqrt(2) * s
print("s =", s, "=", float(sp.N(s)))
print("u =", sp.simplify(u), " v =", sp.simplify(v))
print("r^2 =", sp.simplify(r**2), " ; (9-sqrt17)/16 =", sp.simplify(r**2 - (9 - sp.sqrt(17)) / 16))
print("r = (sqrt(34)-sqrt(2))/8 ?", sp.simplify(r - (sp.sqrt(34) - sp.sqrt(2)) / 8))
print("r = (1/4)*sqrt(9-sqrt17) ?", sp.simplify(r - sp.Rational(1, 4) * sp.sqrt(9 - sp.sqrt(17))))
print("4s^2+s-1 =", sp.simplify(4 * s**2 + s - 1))
X = (s + u) / 2
Y = (s + v) / 2
print("X=(s+u)/2 =", sp.simplify(X), " (= (s+1)/3 ?)", sp.simplify(X - (s + 1) / 3))
print("Y=(s+v)/2 =", sp.simplify(Y), " (= s/3 ?)", sp.simplify(Y - s / 3))
print("1-X =", sp.simplify(1 - X), " (= u ?)", sp.simplify(1 - X - u))
resid2 = {"e1": 2 * s**2, "e2": u**2 + v**2, "e3": u**2 + v**2,
          "m12": (1 - X)**2 + Y**2, "m13": (1 - X)**2 + Y**2,
          "m23": 2 * ((u + v) / 2)**2}
for k, val in resid2.items():
    print(f"  resid^2[{k}] - r^2 =", sp.simplify(val - r**2),
          f"  resid[{k}] =", float(sp.N(sp.sqrt(sp.simplify(val)))))
# exact alphas from the symmetric ansatz
a = -sp.Rational(1, 8) + 9 * sp.sqrt(17) / 136
b = sp.Rational(3, 16) - 3 * sp.sqrt(17) / 272
c = sp.Rational(3, 8) - 3 * sp.sqrt(17) / 136
print("alpha_e1 =", a, "=", float(sp.N(a)))
print("alpha_e2 = alpha_e3 =", b, "=", float(sp.N(b)))
print("alpha_m12 = alpha_m13 =", c, "=", float(sp.N(c)), " ; c - 2b =", sp.simplify(c - 2 * b))
print("sum alpha =", sp.simplify(a + 2 * b + 2 * c))
E = {"e1": (-s / r, -s / r), "e2": (-u / r, -v / r), "e3": (-v / r, -u / r),
     "m12": ((1 - X) / r, -Y / r), "m13": (-Y / r, (1 - X) / r),
     "m23": (-(u + v) / 2 / r, -(u + v) / 2 / r)}
phi = {"e1": (1, 1, 0), "e2": (1, 0, 1), "e3": (1, 0, 0),
       "m12": (1, sp.Rational(1, 2), sp.Rational(1, 2)),
       "m13": (1, sp.Rational(1, 2), 0), "m23": (1, 0, sp.Rational(1, 2))}
alpha = {"e1": a, "e2": b, "e3": b, "m12": c, "m13": c, "m23": 0}
worst = 0
for j in range(3):
    for cc in range(2):
        expr = sp.simplify(sum(alpha[k] * E[k][cc] * phi[k][j] for k in alpha))
        print(f"  annihilation j={j} coord={cc}: {expr}")
        assert expr == 0
obj = sp.simplify(c * (1 - X) / r + c * (1 - X) / r)
print("dual objective 2c(1-X)/r =", obj, " ; objective - r =", sp.simplify(obj - r))
assert sp.simplify(obj - r) == 0
print("A: dual certificate EXACT. E(T) >= r and A* attains r => E(T) = r.")

print()
print("=== B. D/2 via scalar projections max_u E(u.T) ===")
# scalar Chebyshev LP on 6 points: vars alpha0,alpha1,alpha2 (affine in x1,x2), r
def scalar_E(g):
    # a(v) = a0 + a1*v1 + a2*v2 ; minimise r s.t. |g_i - a(v_i)| <= r
    cvec = np.array([0., 0., 0., 1.])
    Arows, bb = [], []
    for i in range(6):
        for sgn in (1, -1):
            row = np.zeros(4)
            row[0] = sgn * 1.0; row[1] = sgn * V[i, 0]; row[2] = sgn * V[i, 1]
            row[3] = -1.0
            Arows.append(row); bb.append(sgn * g[i])
    res = linprog(cvec, A_ub=np.array(Arows), b_ub=np.array(bb),
                  bounds=[(None, None)] * 4, method="highs")
    return res.fun
best = (0.0, None)
for deg in range(0, 360):
    th = math.radians(deg)
    uu = np.array([math.cos(th), math.sin(th)])
    e = scalar_E(T @ uu)
    if e > best[0]:
        best = (e, deg)
print(f"max over 360 directions of E(u.T) = {best[0]:.10f} at theta={best[1]} deg")
print("=> sup ||E_P-E_Q|| = 2*that =", 2 * best[0], " ; D/2 =", best[0])
# exact direction u=(-1,0): g = -T1, exhibit affine a with max resid 1/2
g = -T[:, 0]
print("u=(-1,0): E =", scalar_E(g), " (exact 1/2; affine a(e1)=a(e2)=-1/2, a(e3)=+1/2)")

print()
print("=== C. Exact vertex enumeration (Fractions) ===")
Vf = [(Fraction(1), Fraction(0), Fraction(0)), (Fraction(0), Fraction(1), Fraction(0)),
      (Fraction(0), Fraction(0), Fraction(1)), (Fraction(1, 2), Fraction(1, 2), Fraction(0)),
      (Fraction(1, 2), Fraction(0), Fraction(1, 2)), (Fraction(0), Fraction(1, 2), Fraction(1, 2))]
Tf = [(Fraction(0), Fraction(0))] * 3 + [(Fraction(1), Fraction(0)),
      (Fraction(0), Fraction(1)), (Fraction(0), Fraction(0))]


def solve4(rows, rhs):
    n = 4
    A = [row[:] + [rhs[i]] for i, row in enumerate(rows)]
    for col in range(n):
        piv = next((rr for rr in range(col, n) if A[rr][col] != 0), None)
        if piv is None:
            return None
        A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        A[col] = [x / pv for x in A[col]]
        for rr in range(n):
            if rr != col and A[rr][col] != 0:
                fac = A[rr][col]
                A[rr] = [x - fac * y for x, y in zip(A[rr], A[col])]
    return [A[i][n] for i in range(n)]


rows = [[Fraction(1) if k < 6 else Fraction(0) for k in range(12)],
        [Fraction(0) if k < 6 else Fraction(1) for k in range(12)],
        [Vf[k][0] if k < 6 else -Vf[k - 6][0] for k in range(12)],
        [Vf[k][1] if k < 6 else -Vf[k - 6][1] for k in range(12)]]
rhs = [Fraction(1), Fraction(1), Fraction(0), Fraction(0)]
for norm_name, objfun in [("euclidean-sq", lambda w: w[0]**2 + w[1]**2),
                          ("l1", lambda w: abs(w[0]) + abs(w[1]))]:
    best = (Fraction(-1), None)
    cnt = 0
    for S in combinations(range(12), 4):
        M = [[rows[r][k] for k in S] for r in range(4)]
        sol = solve4(M, rhs)
        if sol is None or any(x < 0 for x in sol):
            continue
        cnt += 1
        pq = [Fraction(0)] * 12
        for k, s_ in zip(S, sol):
            pq[k] = s_
        p, q = pq[:6], pq[6:]
        w = (sum(p[i] * Tf[i][0] for i in range(6)) - sum(q[i] * Tf[i][0] for i in range(6)),
             sum(p[i] * Tf[i][1] for i in range(6)) - sum(q[i] * Tf[i][1] for i in range(6)))
        val = objfun(w)
        if val > best[0]:
            best = (val, (S, w, p, q))
    val, (S, w, p, q) = best
    print(f"{norm_name}: feasible BFS={cnt}, max={val} (={float(val):.6f}), "
          f"(D/2)={float(val) / 2 if norm_name == 'l1' else math.sqrt(float(val)) / 2:.6f}")
    print(f"   attaining p={[str(x) for x in p]} q={[str(x) for x in q]} w=({w[0]},{w[1]})")
    print(f"   barycentre p={[str(sum(p[i] * Vf[i][s] for i in range(6))) for s in range(3)]}, "
          f"q={[str(sum(q[i] * Vf[i][s] for i in range(6))) for s in range(3)]}")

print()
print("=== D. Direct evaluations ===")
print("Euclidean attaining pair: P=(e1+e2)/2, Q=delta_m12: bary both (1/2,1/2,0);")
print("  E_P[T]=(0,0), E_Q[T]=(1,0), ||diff||=1 exactly => D/2 >= 0.5; with C, D/2 = 0.5.")
print("l1 upper-bound A: A(e1)=(0,0), A(e2)=(2/3,0), A(e3)=(0,2/3):")
Ae = np.array([[0., 0.], [2 / 3, 0.], [0., 2 / 3]])
print("  l1 residual norms:", np.round(np.sum(np.abs(T - V @ Ae), axis=1), 6),
      "=> E(T)_l1 <= 2/3; with (D/2)_l1 = 2/3 <= E, equality.")
print()
print("RATIO: E(T) =", float(sp.N(r)), " D/2 = 0.5, E/(D/2) =", float(sp.N(r)) / 0.5)
print("exact ratio = (sqrt(34)-sqrt(2))/4 =", float(sp.N((sp.sqrt(34) - sp.sqrt(2)) / 4)))
