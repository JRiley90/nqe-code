"""Frontier 4 follow-up — numerical checks (25 Nov 2026).
1. Verify the balanced-merging lemma: |E_P[f] - f(m)| <= ceil(log2 k) * Delta(f)
   for random PL functions f on the 2-simplex and random k-atom measures P.
2. Scalar sharpness search on Delta_2: E/Delta for closed-form families + random PL f.
   E via LP (scipy linprog); Delta via dense sampling with PL interpolation.
All checks are evidence only, not proofs.
"""
import numpy as np
from scipy.optimize import linprog
from scipy.spatial import Delaunay
from scipy.interpolate import LinearNDInterpolator

rng = np.random.default_rng(20261125)

# ---- triangular grid on Delta_2 = {(p,q): p,q>=0, p+q<=1} ----
def grid_points(N):
    pts = []
    for i in range(N + 1):
        for j in range(N + 1 - i):
            pts.append((i / N, j / N))
    return np.array(pts)

def make_interp(pts, vals):
    tri = Delaunay(pts)
    return LinearNDInterpolator(tri, vals)

def delta_of(f_interp, pts, n_pairs=4000, lam_grid=np.linspace(0, 1, 17)):
    """Sampled Delta(f) = sup |f(lam x+(1-lam)y) - lam f(x)-(1-lam)f(y)|."""
    idx = rng.integers(0, len(pts), size=(n_pairs, 2))
    X, Y = pts[idx[:, 0]], pts[idx[:, 1]]
    fx, fy = f_interp(X), f_interp(Y)
    best = 0.0
    for lam in lam_grid:
        mid = lam * X + (1 - lam) * Y
        fm = f_interp(mid)
        d = np.nanmax(np.abs(fm - (lam * fx + (1 - lam) * fy)))
        best = max(best, d)
    return best

def E_of(pts, vals):
    """E(f) = min over affine a of max |f-a|, LP over grid points."""
    n = len(pts)
    # variables: a0, a1, a2, t ; minimise t
    c = np.array([0, 0, 0, 1.0])
    A = np.zeros((2 * n, 4))
    b = np.zeros(2 * n)
    A[:n, 0] = 1; A[:n, 1] = pts[:, 0]; A[:n, 2] = pts[:, 1]; A[:n, 3] = -1
    b[:n] = vals
    A[n:, 0] = -1; A[n:, 1] = -pts[:, 0]; A[n:, 2] = -pts[:, 1]; A[n:, 3] = -1
    b[n:] = -vals
    res = linprog(c, A_ub=A, b_ub=b, bounds=[(None, None)] * 3 + [(0, None)],
                  method="highs")
    assert res.success, res.message
    return res.fun

# ---------------- 1. merging lemma check ----------------
print("=== 1. balanced-merging lemma ===")
N = 12
pts = grid_points(N)
worst_ratio = 0.0
worst = None
for trial in range(60):
    vals = rng.normal(size=len(pts))
    # smooth a little so Delta is not degenerate
    vals = vals + 0.5 * np.sin(6 * pts[:, 0]) * np.cos(6 * pts[:, 1])
    fi = make_interp(pts, vals)
    D = delta_of(fi, pts, n_pairs=2500)
    if D < 1e-9:
        continue
    for k in [2, 3, 4, 5, 8, 9]:
        sel = rng.choice(len(pts), size=k, replace=False)
        w = rng.random(k); w /= w.sum()
        m = (w[:, None] * pts[sel]).sum(axis=0)
        Ep = (w * vals[sel]).sum()
        fm = float(fi(m))
        lhs = abs(Ep - fm)
        bound = np.ceil(np.log2(k)) * D
        ratio = lhs / D if D > 0 else 0
        if ratio > worst_ratio:
            worst_ratio, worst = ratio, (trial, k, lhs, D)
        assert lhs <= bound + 1e-9, (trial, k, lhs, bound)
print(f"merging lemma holds on all trials; worst |E_P[f]-f(m)|/Delta = {worst_ratio:.4f} "
      f"(trial {worst[0]}, k={worst[1]}; ceil(log2 k) for that k = {np.ceil(np.log2(worst[1]))})")
print(f"  -> worst ratio {worst_ratio:.3f} vs merging bound ceil(log2 k); "
      f"linear (k-1) bound would allow up to {worst[1]-1}")

# ---------------- 2. scalar sharpness on Delta_2 ----------------
print("\n=== 2. scalar E/Delta on Delta_2 (closed forms + random PL) ===")
N2 = 16
pts2 = grid_points(N2)
p, q = pts2[:, 0], pts2[:, 1]
r = 1 - p - q

def report(name, vals):
    fi = make_interp(pts2, vals)
    D = delta_of(fi, pts2, n_pairs=6000)
    E = E_of(pts2, vals)
    print(f"  {name:38s} Delta={D:.4f} E={E:.4f} E/Delta={E/D:.4f}")
    return E / D

# closed forms (p,q,r barycentric)
report("purity p^2+q^2+r^2", p**2 + q**2 + r**2)
report("H* -p^2-pq+q^2", -p**2 - p*q + q**2)
report("tent 1-((3/2)max(p,q,r)-1/2)", 1 - 1.5 * (np.maximum(np.maximum(p, q), r) - 1/3))
report("max-coord max(p,q,r)", np.maximum(np.maximum(p, q), r))
report("convex tent (3max-1)/2", (3 * np.maximum(np.maximum(p, q), r) - 1) / 2)
report("|p-q|", np.abs(p - q))
report("p^2+pq+q^2", p**2 + p*q + q**2)
report("p^2-q^2", p**2 - q**2)
report("sin(3p)cos(3q)", np.sin(3 * p) * np.cos(3 * q))
report("exp(p-q)", np.exp(p - q))
report("sqrt(p+q)", np.sqrt(p + q))
report("min(p,q,r)", np.minimum(np.minimum(p, q), r))
report("-min(p,q,r)", -np.minimum(np.minimum(p, q), r))
report("p*q", p * q)
report("p^2", p**2)

best = (0, None)
for trial in range(120):
    vals = rng.normal(size=len(pts2))
    # random smooth-ish PL functions: low-frequency random Fourier on the simplex
    vals = (np.sin(2 * np.pi * (rng.random() * p + rng.random() * q) + rng.random() * 6)
            + 0.7 * np.cos(2 * np.pi * (rng.random() * p - rng.random() * q)))
    fi = make_interp(pts2, vals)
    D = delta_of(fi, pts2, n_pairs=3000)
    if D < 1e-9:
        continue
    E = E_of(pts2, vals)
    ratio = E / D
    if ratio > best[0]:
        best = (ratio, trial)
print(f"  best random PL ratio: {best[0]:.4f} (trial {best[1]}); "
      f"known lower bound 1-1/3 = 0.6667; improved upper bound ceil(log2 9) = 4")
