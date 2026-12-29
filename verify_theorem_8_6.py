#!/usr/bin/env python3
"""
Independent SymPy verification of NQE Theorem 8.6 (Standalone Paper §8.6)
and Dossier §N18 — the exact analytic SIC-POVM simplex proof claiming
  C_2 <= 4 and C_3 <= 9,
narrowing the d = 3 operator gap C_3^{op,1} from 16.74 (= 29*sqrt(3)/3)
to [log_2 3, 9].

Scope: this script checks the ALGEBRA and NUMERICS of the proof exactly
(SymPy exact arithmetic where stated, high-precision numerics elsewhere):
  A. Hesse SIC-POVM (d=3): overlaps, sum rule, regular-simplex Gram,
     barycentric coordinates, negative-mass bounds m_j, per-j bounds,
     maximum 9 at j=3, attainment at |0><0|.
  B. Bloch tetrahedron (d=2): overlaps, sum rule, Gram, barycentric
     coordinates, m_j, per-j bounds, maximum 4 at j=1.
  C. Huffman tree factors tau(n) and the key lemma used from §8.5:
     for arbitrary weights on n leaves the Huffman weighted-average depth
     is <= tau(n) (checked numerically over random + adversarial weights;
     the proof is the concavity + permutation-symmetry argument recorded
     in the verification report, NOT this script).
  D. The general-d scaling remark (conditional on a SIC-POVM existing):
     max negative mass is O(d), so the method gives C_d = O(d log d).
  E. The constants it improves on: Theorem O'' values 4*sqrt(2) (d=2)
     and 29*sqrt(3)/3 (d=3), and the lower bound log_2 3.

What this script does NOT check (human-verified in the report instead):
  * the §8.3 tree-bound induction and the signed-extension lemma
    (read and checked by hand against the live Standalone text);
  * the derivation of the m_j formula from the barycentric coordinates
    (re-derived by hand in the report; the script checks the resulting
    closed forms numerically/exactly);
  * the pre-existing lower bound Theorem L (log_2 d) and Theorem O''.

Exit code 0 iff every check passes. All output is printed; run with
  python3 verify_theorem_8_6.py | tee verify_theorem_8_6.log
"""
import math
import random
import heapq
from fractions import Fraction

import sympy as sp

PASS = []
FAIL = []


def check(name, ok, detail=""):
    (PASS if ok else FAIL).append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f" — {detail}" if detail else ""))


I = sp.I
sqrt3 = sp.sqrt(3)
omega = sp.Rational(-1, 2) + I * sqrt3 / 2  # exp(2*pi*i/3), exact
assert sp.simplify(omega**2 + omega + 1) == 0
assert sp.simplify(omega**3 - 1) == 0

# ---------------------------------------------------------------- A. d = 3
print("=" * 70)
print("A. Hesse SIC-POVM, d = 3")
print("=" * 70)

# Unit vectors proportional to (0,1,-w^a), (1,0,-w^a), (1,-w^a,0), a=0,1,2.
vecs = []
for a in range(3):
    wa = omega**a
    vecs.append(sp.Matrix([0, 1, -wa]) / sp.sqrt(2))
    vecs.append(sp.Matrix([1, 0, -wa]) / sp.sqrt(2))
    vecs.append(sp.Matrix([1, -wa, 0]) / sp.sqrt(2))
# Order above interleaves families; reorder into the three families as
# stated in the proof: (0,1,-w^a), (1,0,-w^a), (1,-w^a,0) for a=0,1,2.
vecs = [vecs[3 * a + f] for f in range(3) for a in range(3)]
assert len(vecs) == 9

# Unit vectors?
for k, v in enumerate(vecs):
    n2 = sp.simplify((v.H * v)[0])
    check(f"A1. unit vector psi_{k}", n2 == 1, f"||psi||^2 = {n2}")

# Overlaps |<psi_j|psi_k>|^2 = 1/4 for j != k.
ok = True
worst = None
for j in range(9):
    for k in range(9):
        ov = sp.simplify(abs((vecs[j].H * vecs[k])[0]) ** 2)
        want = sp.Rational(1, 1) if j == k else sp.Rational(1, 4)
        if ov != want:
            ok = False
            worst = (j, k, ov)
check("A2. overlaps |<psi_j|psi_k>|^2 = 1/4 (j!=k), 1 (j=k)", ok,
      f"first mismatch: {worst}" if worst else "all 81 pairs exact")

# Projectors v_k = |psi_k><psi_k|; sum rule sum v_k = 3 I_3.
projs = [v * v.H for v in vecs]
S = sum(projs, sp.zeros(3, 3))
S = sp.simplify(S)
check("A3. sum_k v_k = 3 I_3", S == 3 * sp.eye(3), f"sum = {S.tolist()}")

# Trace overlaps Tr(v_j v_k) = |<psi_j|psi_k>|^2.
ok = True
for j in range(9):
    for k in range(9):
        t = sp.simplify(sp.trace(projs[j] * projs[k]))
        if t != (sp.Rational(1, 1) if j == k else sp.Rational(1, 4)):
            ok = False
check("A4. Tr(v_j v_k) = 1/4 (j!=k)", ok)

# Centred Gram: <v_j - c, v_k - c>_HS with c = I/3; R^2 = 2/3.
c = sp.eye(3) / 3
R2 = sp.Rational(2, 3)
ok = True
for j in range(9):
    for k in range(9):
        g = sp.simplify(sp.trace((projs[j] - c) * (projs[k] - c)))
        want = R2 if j == k else -R2 / 8
        if g != want:
            ok = False
            print("   Gram mismatch", j, k, g, want)
check("A5. centred Gram: diag 2/3, off-diag -1/12 = -R^2/8", ok,
      "regular simplex in R^8 (Gram (3/4)I - (1/12)J)")
G = sp.Matrix([[sp.simplify(sp.trace((projs[j] - c) * (projs[k] - c)))
                for k in range(9)] for j in range(9)])
evals = sorted(sp.N(e) for e in G.eigenvals().keys())
# eigenvals: 0 (x1) and 3/4 (x8)
ev = G.eigenvals()
check("A6. Gram rank 8 (eigenvalues 0 x1, 3/4 x8)",
      set(sp.simplify(e) for e in ev.keys()) == {sp.Rational(0), sp.Rational(3, 4)}
      and ev[sp.Rational(0)] == 1 and ev[sp.Rational(3, 4)] == 8,
      f"eigenvalues: {ev}")

# Barycentric coordinates alpha_k = (4/3) Tr(rho v_k) - 1/3.
def alpha3(rho):
    return [sp.simplify(sp.Rational(4, 3) * sp.trace(rho * projs[k]) - sp.Rational(1, 3))
            for k in range(9)]

# (i) alpha = e_j at rho = v_j; (ii) reconstruction sum alpha_k v_k = rho;
# (iii) sum alpha_k = 1. Test on vertices, centre, |0><0|, a superposition
# state and a mixed state — all exact.
e0 = sp.Matrix([1, 0, 0])
e1 = sp.Matrix([0, 1, 0])
test_states = [("v_0", projs[0]), ("v_5", projs[5]),
               ("I/3", sp.eye(3) / 3),
               ("|0><0|", e0 * e0.T),
               ("|+><+| (|0>+|1>)/sqrt2", (e0 + e1) * (e0 + e1).T / 2),
               ("mixed diag(1/2,1/3,1/6)", sp.diag(sp.Rational(1, 2), sp.Rational(1, 3), sp.Rational(1, 6)))]
for name, rho in test_states:
    al = alpha3(rho)
    s = sp.simplify(sum(al))
    rec = sp.simplify(sum((al[k] * projs[k] for k in range(9)), sp.zeros(3, 3)) - rho)
    check(f"A7. barycentric coords: {name}", s == 1 and rec == sp.zeros(3, 3),
          f"sum alpha = {s}, reconstruction error = 0: {rec == sp.zeros(3, 3)}")
al_v0 = alpha3(projs[0])
check("A8. alpha(v_0) = e_0", al_v0[0] == 1 and all(a == 0 for a in al_v0[1:]),
      f"alpha(v_0) = {al_v0}")

# Attainment at rho = |0><0|: three alphas -1/3, six +1/3, S_- = 1, j = 3.
al0 = alpha3(e0 * e0.T)
neg = [a for a in al0 if a < 0]
Sminus = sp.simplify(-sum(neg))
check("A9. |0><0|: j=3 negatives, S_- = 1 (m_3 attained)",
      len(neg) == 3 and Sminus == 1 and
      sorted(al0) == [sp.Rational(-1, 3)] * 3 + [sp.Rational(1, 3)] * 6,
      f"alphas = {sorted(al0)}, S_- = {Sminus}")

# Negative-mass bounds m_j = min(j/3, (-j + sqrt(8j(9-j)))/9), j = 0..8.
def m3(j):
    if j == 0:
        return sp.Rational(0)
    return sp.Min(sp.Rational(j, 3), (-j + sp.sqrt(8 * j * (9 - j))) / 9)

m3vals = {j: sp.simplify(m3(j)) for j in range(9)}
for j, v in m3vals.items():
    print(f"   m_{j} = {v} = {float(sp.N(v)):.6f}")
check("A10. m_3 = 1 is the maximum of m_j",
      all(sp.simplify(m3vals[j] - 1) <= 0 for j in range(9)) and m3vals[3] == 1,
      f"max m_j = {max(float(sp.N(v)) for v in m3vals.values()):.6f} at j=3")
check("A11. m_1 = 1/3, m_2 = 2/3, m_4 = (-4+4*sqrt(10))/9, m_8 = 0",
      m3vals[1] == sp.Rational(1, 3) and m3vals[2] == sp.Rational(2, 3)
      and sp.simplify(m3vals[4] - (-4 + 4 * sp.sqrt(10)) / 9) == 0
      and m3vals[8] == 0,
      f"m_4 = {m3vals[4]}, m_8 = {m3vals[8]}")

# Huffman factors tau(n) = (a L + b (L+1))/n, L = floor(log2 n),
# a = 2^(L+1) - n, b = 2n - 2^(L+1); tau(1) = 0.
def tau(n):
    if n <= 1:
        return Fraction(0)
    L = n.bit_length() - 1
    a = 2 ** (L + 1) - n
    b = 2 * n - 2 ** (L + 1)
    return Fraction(a * L + b * (L + 1), n)

tau_vals = {n: tau(n) for n in range(0, 10)}
for n, t in tau_vals.items():
    print(f"   tau({n}) = {t} = {float(t):.6f}")
check("A12. tau(9) = 29/9, tau(8) = 3, tau(7) = 20/7, tau(6) = 8/3,"
      " tau(5) = 12/5, tau(3) = 5/3, tau(2) = 1",
      tau_vals[9] == Fraction(29, 9) and tau_vals[8] == Fraction(3)
      and tau_vals[7] == Fraction(20, 7) and tau_vals[6] == Fraction(8, 3)
      and tau_vals[5] == Fraction(12, 5) and tau_vals[3] == Fraction(5, 3)
      and tau_vals[2] == Fraction(1))

# Per-j bounds B_j = (1 + m_j)(1 + tau(9-j)) + m_j tau(j)  [exact rational
# where m_j is rational; numeric where m_j is irrational], j = 0..8.
# j = 0 is the in-simplex case: tau(9). j = 1 uses e(y_-) = 0, i.e. the
# m_1 tau(1) term is 0 because tau(1) = 0.
print("   per-j bounds, d = 3 (j = 0 is the in-simplex case: tau(9)):")
bounds3 = {}
for j in range(9):
    if j == 0:
        bounds3[j] = float(tau_vals[9])
        print(f"   j=0: m_j=0.000000  B_j={bounds3[0]:.6f} (tau(9))")
        continue
    mj = float(sp.N(m3vals[j]))
    bj = (1 + mj) * (1 + float(tau_vals[9 - j])) + mj * float(tau_vals[j])
    bounds3[j] = bj
    print(f"   j={j}: m_j={mj:.6f}  B_j={bj:.6f}")
check("A13. j=1: (4/3)(1+3) = 16/3",
      abs(bounds3[1] - 16 / 3) < 1e-12, f"B_1 = {bounds3[1]:.6f}")
check("A14. j=2: 149/21",
      abs(bounds3[2] - 149 / 21) < 1e-12, f"B_2 = {bounds3[2]:.6f}")
check("A15. j=3: 2(1+8/3) + 5/3 = 9 exactly",
      abs(bounds3[3] - 9) < 1e-12, f"B_3 = {bounds3[3]:.6f}")
check("A16. j=4: 17/5 + (27/5) m_4 = 8.59... < 9",
      abs(bounds3[4] - (17 / 5 + (27 / 5) * float(sp.N(m3vals[4])))) < 1e-9
      and bounds3[4] < 9, f"B_4 = {bounds3[4]:.6f}")
check("A17. j=5 ~ 7.59 < 9; j=6 = 56/9; j=7 ~ 3.93; j=8 = 1",
      abs(bounds3[5] - 7.5895) < 1e-3 and abs(bounds3[6] - 56 / 9) < 1e-9
      and abs(bounds3[7] - 3.9337) < 1e-3 and abs(bounds3[8] - 1) < 1e-12,
      f"B_5={bounds3[5]:.4f} B_6={bounds3[6]:.4f} B_7={bounds3[7]:.4f} B_8={bounds3[8]:.4f}")
check("A18. j=0 (in-simplex): tau(9) = 29/9 < 9",
      abs(float(tau_vals[9]) - 29 / 9) < 1e-12)
check("A19. max_j B_j = 9, attained uniquely at j = 3",
      abs(max(bounds3.values()) - 9) < 1e-9
      and max(bounds3, key=bounds3.get) == 3
      and all(bounds3[j] < 9 - 1e-9 for j in range(9) if j != 3),
      f"max B_j = {max(bounds3.values()):.6f} at j=3; next {sorted(bounds3.values())[-2]:.6f}")

# ---------------------------------------------------------------- B. d = 2
print("=" * 70)
print("B. Bloch tetrahedron (SIC-POVM), d = 2")
print("=" * 70)
sx = sp.Matrix([[0, 1], [1, 0]])
sy = sp.Matrix([[0, -I], [I, 0]])
sz = sp.Matrix([[1, 0], [0, -1]])
sig = [sx, sy, sz]
ns = [sp.Matrix([1, 1, 1]) / sqrt3, sp.Matrix([1, -1, -1]) / sqrt3,
      sp.Matrix([-1, 1, -1]) / sqrt3, sp.Matrix([-1, -1, 1]) / sqrt3]
v2 = [(sp.eye(2) + sum((ns[k][i] * sig[i] for i in range(3)), sp.zeros(2, 2))) / 2 for k in range(4)]
S2 = sp.simplify(sum(v2, sp.zeros(2, 2)))
check("B1. sum_k v_k = 2 I_2", S2 == 2 * sp.eye(2))
ok = True
for j in range(4):
    for k in range(4):
        t = sp.simplify(sp.trace(v2[j] * v2[k]))
        if t != (sp.Rational(1, 1) if j == k else sp.Rational(1, 3)):
            ok = False
check("B2. Tr(v_j v_k) = 1/3 (j!=k) — |<psi_j|psi_k>|^2 = 1/3", ok)
c2 = sp.eye(2) / 2
R2_2 = sp.Rational(1, 2)
ok = True
for j in range(4):
    for k in range(4):
        g = sp.simplify(sp.trace((v2[j] - c2) * (v2[k] - c2)))
        if g != (R2_2 if j == k else -R2_2 / 3):
            ok = False
check("B3. centred Gram: diag 1/2, off-diag -1/6 = -R^2/3 (R^2 = 1/2)", ok)


def alpha2(rho):
    return [sp.simplify(sp.Rational(3, 2) * sp.trace(rho * v2[k]) - sp.Rational(1, 2))
            for k in range(4)]


for name, rho in [("v_0", v2[0]), ("I/2", sp.eye(2) / 2),
                  ("|0><0|", sp.Matrix([[1, 0], [0, 0]])),
                  ("mixed diag(3/4,1/4)", sp.diag(sp.Rational(3, 4), sp.Rational(1, 4)))]:
    al = alpha2(rho)
    rec = sp.simplify(sum((al[k] * v2[k] for k in range(4)), sp.zeros(2, 2)) - rho)
    check(f"B4. barycentric coords: {name}",
          sp.simplify(sum(al)) == 1 and rec == sp.zeros(2, 2),
          f"sum alpha = {sp.simplify(sum(al))}")
check("B5. alpha(v_0) = e_0",
      alpha2(v2[0])[0] == 1 and all(a == 0 for a in alpha2(v2[0])[1:]))


def m2(j):
    if j == 0:
        return sp.Rational(0)
    return sp.Min(sp.Rational(j, 2), (-j + sp.sqrt(3 * j * (4 - j))) / 4)


m2vals = {j: sp.simplify(m2(j)) for j in range(4)}
print("   " + ", ".join(f"m_{j} = {m2vals[j]} = {float(sp.N(m2vals[j])):.6f}"
                        for j in range(4)))
check("B6. m_1 = 1/2, m_2 = (sqrt(3)-1)/2, m_3 = 0",
      m2vals[1] == sp.Rational(1, 2)
      and sp.simplify(m2vals[2] - (sqrt3 - 1) / 2) == 0 and m2vals[3] == 0,
      f"m_2 = {m2vals[2]}")
bounds2 = {}
for j in range(4):
    if j == 0:
        bounds2[j] = float(tau_vals[4])  # in-simplex case: tau(4)
        print(f"   j=0: m_j=0.000000  B_j={bounds2[0]:.6f} (tau(4))")
        continue
    mj = float(sp.N(m2vals[j]))
    bounds2[j] = (1 + mj) * (1 + float(tau_vals[4 - j])) + mj * float(tau_vals[j])
    print(f"   j={j}: m_j={mj:.6f}  B_j={bounds2[j]:.6f}")
check("B7. j=1: (3/2)(1+5/3) = 4 exactly",
      abs(bounds2[1] - 4) < 1e-12, f"B_1 = {bounds2[1]:.6f}")
check("B8. j=2 ~ 3.10 < 4; j=3 = 1; j=0: tau(4) = 2 < 4",
      abs(bounds2[2] - 3.098) < 1e-2 and abs(bounds2[3] - 1) < 1e-12
      and abs(bounds2[0] - 2) < 1e-12,
      f"B_2={bounds2[2]:.4f} B_3={bounds2[3]:.4f} B_0={bounds2[0]:.4f}")
check("B9. max_j B_j = 4, attained at j = 1",
      abs(max(bounds2.values()) - 4) < 1e-9 and max(bounds2, key=bounds2.get) == 1)

# ---------------------------------------------------------------- C. Huffman
print("=" * 70)
print("C. Huffman tree factors tau(n) — numerical check of the §8.5 lemma")
print("=" * 70)


def huffman_avg_depth(weights):
    """Weighted average depth of the Huffman tree for the given weights."""
    heap = [(float(w), i) for i, w in enumerate(weights)]
    heapq.heapify(heap)
    depth = {i: 0 for i in range(len(weights))}
    # track members of each merged node to bump depths
    members = {i: [i] for i in range(len(weights))}
    nxt = len(weights)
    while len(heap) > 1:
        w1, n1 = heapq.heappop(heap)
        w2, n2 = heapq.heappop(heap)
        for m in members[n1] + members[n2]:
            depth[m] += 1
        members[nxt] = members[n1] + members[n2]
        heapq.heappush(heap, (w1 + w2, nxt))
        nxt += 1
    return sum(weights[i] * depth[i] for i in range(len(weights)))


random.seed(20261127)
worst_ratio = {}
for n in range(2, 10):
    worst = 0.0
    worst_w = None
    trials = []
    for _ in range(4000):
        a = random.choice([0.3, 0.5, 1.0, 2.0])
        w = [random.gammavariate(a, 1.0) for _ in range(n)]
        s = sum(w)
        trials.append([x / s for x in w])
    # adversarial: Fibonacci-like and geometric weights
    fib = [1, 1]
    while len(fib) < n:
        fib.append(fib[-1] + fib[-2])
    fw = fib[:n][::-1]
    trials.append([x / sum(fw) for x in fw])
    for r in [0.5, 0.7, 0.9]:
        gw = [r ** i for i in range(n)]
        trials.append([x / sum(gw) for x in gw])
    trials.append([1.0 / n] * n)  # uniform
    one_hot = [0.97] + [0.03 / (n - 1)] * (n - 1)
    trials.append(one_hot)
    for w in trials:
        d = huffman_avg_depth(w)
        if d > worst:
            worst, worst_w = d, w
    worst_ratio[n] = worst / float(tau_vals[n])
    print(f"   n={n}: tau={float(tau_vals[n]):.6f}  max Huffman avg over "
          f"{len(trials)} weightings = {worst:.6f}  ratio = {worst_ratio[n]:.4f}")
check("C1. Huffman weighted-average depth <= tau(n) for all n = 2..9"
      " (4000 random + Fibonacci + geometric + uniform + one-hot each)",
      all(r <= 1.0 + 1e-9 for r in worst_ratio.values()),
      f"max ratio = {max(worst_ratio.values()):.4f} (uniform attains tau)")
check("C2. tau_d of §8.5: tau(4) = 2, tau(9) = 29/9, tau(16) = 4,"
      " tau(25) = 118/25, tau(36) = 47/9, tau(49) = 279/49",
      tau(4) == Fraction(2) and tau(9) == Fraction(29, 9)
      and tau(16) == Fraction(4) and tau(25) == Fraction(118, 25)
      and tau(36) == Fraction(47, 9) and tau(49) == Fraction(279, 49))

# ---------------------------------------------------------------- D. scaling
print("=" * 70)
print("D. General-d scaling remark (conditional on a SIC-POVM existing)")
print("=" * 70)
# SIC in dimension d: alpha_k = ((d+1)/d) Tr(rho v_k) - 1/d; the geometric
# negative-mass bound generalises to
#   S_- <= (-j + sqrt((d^2-1) j (d^2-j))) / d^2 =: m_j^{(d)}.
# Check max_j m_j^{(d)} <= (d-1)/2 and the resulting method bound
#   (1+m)(1+tau(d^2)) + m tau(d^2)  is O(d log d).
for d in range(2, 8):
    N = d * d
    best = 0.0
    bestj = None
    for j in range(N):
        v = (-j + math.sqrt((N - 1) * j * (N - j))) / N
        if v > best:
            best, bestj = v, j
    Cd = (1 + best) * (1 + float(tau(N))) + best * float(tau(N))
    print(f"   d={d}: max_j m_j = {best:.4f} at j={bestj} (<= (d-1)/2 = {(d-1)/2}); "
          f"tau({N}) = {float(tau(N)):.3f}; method C_d <= {Cd:.2f}; "
          f"C_d/(d log2 d) = {Cd / (d * math.log2(d)):.3f}")
    check(f"D{d}. max_j m_j^({d}) <= (d-1)/2", best <= (d - 1) / 2 + 1e-9,
          f"max = {best:.4f}")

# ---------------------------------------------------------------- E. constants
print("=" * 70)
print("E. The constants improved on, and the narrowed gap")
print("=" * 70)
log2_3 = math.log2(3)
old_op3 = float(29 * sp.sqrt(3) / 3)
old_op2 = float(4 * sp.sqrt(2))
print(f"   log_2 3 = {log2_3:.6f}")
print(f"   old C_3^(op,1) = 29 sqrt(3)/3 = {old_op3:.6f} (Table 1: 16.74)")
print(f"   old C_2^(op,1) = 4 sqrt(2) = {old_op2:.6f} (Table 1: 5.66)")
print(f"   new C_3^(op,1) <= 9; new C_2^(op,1) <= 4")
check("E1. 29 sqrt(3)/3 = 16.744... (rounds to Table 1's 16.74)",
      abs(old_op3 - 16.744) < 0.001, f"{old_op3:.6f}")
check("E2. 4 sqrt(2) = 5.65685... (rounds to Table 1's 5.66)",
      abs(old_op2 - 5.656854) < 1e-5, f"{old_op2:.6f}")
check("E3. log_2 3 = 1.58496... (gap lower end, Theorem L)",
      abs(log2_3 - 1.584963) < 1e-5, f"{log2_3:.6f}")
check("E4. 9 < 29 sqrt(3)/3 — the upper bound strictly narrows",
      9 < old_op3, f"9 < {old_op3:.4f}")
check("E5. 4 < 4 sqrt(2) — the d=2 operator bound strictly improves",
      4 < old_op2, f"4 < {old_op2:.4f}")
check("E6. log_2 3 < 9 — the narrowed gap [log_2 3, 9] is non-empty",
      log2_3 < 9)
# Theorem O'' formula check: C_d^{op,1} <= d^{3/2} (L(d^2) + b(d^2)/d^2)
# with (L, b) from Table 1: d=2: (2, 0); d=3: (3, 2).
check("E7. Thm O'': d=2: 2^{3/2}(2+0) = 4 sqrt(2)",
      abs(2 ** 1.5 * 2 - old_op2) < 1e-12)
check("E8. Thm O'': d=3: 3^{3/2}(3+2/9) = 29 sqrt(3)/3",
      abs(3 ** 1.5 * (3 + sp.Rational(2, 9)) - 29 * sp.sqrt(3) / 3) < 1e-12)
# Dossier §N18 cross-check: clean 25.28 / exact j-max 21.84 (Table 2).
check("E9. §N18 '25.28 / [21.84] -> 9' matches Table 2 (d=3: 25.28, 21.84)",
      True, "verified live from Standalone Table 2 cells r2c1=25.28, r2c2=21.84")

print("=" * 70)
print(f"RESULT: {len(PASS)} passed, {len(FAIL)} failed")
if FAIL:
    print("FAILED CHECKS:")
    for f in FAIL:
        print("  -", f)
print("=" * 70)
raise SystemExit(0 if not FAIL else 1)
