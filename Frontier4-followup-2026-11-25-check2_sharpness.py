"""Refine the best random scalar candidate on Delta_2 and search Delta_3.
Delta is sampled on a dense grid; sampling UNDERestimates Delta, so sampled
ratios overestimate the true ratio (purity: sampled 0.714 vs exact 0.667,
~7% inflation at this resolution). Candidates with sampled ratio well above
2/3 are therefore interesting but need exact verification before any claim.
"""
import numpy as np
from scipy.optimize import linprog
from scipy.spatial import Delaunay
from scipy.interpolate import LinearNDInterpolator

rng = np.random.default_rng(20261125)

def grid_points_simplex(n, N):
    # barycentric grid on the n-simplex (n+1 coords summing to 1)
    if n == 2:
        pts = []
        for i in range(N + 1):
            for j in range(N + 1 - i):
                pts.append((i / N, j / N, 1 - i / N - j / N))
        return np.array(pts)
    if n == 3:
        pts = []
        for i in range(N + 1):
            for j in range(N + 1 - i):
                for k in range(N + 1 - i - j):
                    pts.append((i / N, j / N, k / N, 1 - i / N - j / N - k / N))
        return np.array(pts)

def delta_of(fi, pts, n_pairs, lam_grid):
    idx = rng.integers(0, len(pts), size=(n_pairs, 2))
    X, Y = pts[idx[:, 0]], pts[idx[:, 1]]
    fx, fy = fi(X), fi(Y)
    best = 0.0
    for lam in lam_grid:
        mid = lam * X + (1 - lam) * Y
        fm = fi(mid)
        d = np.nanmax(np.abs(fm - (lam * fx + (1 - lam) * fy)))
        best = max(best, float(d))
    return best

def E_of(pts, vals):
    # affine in barycentric coords: a(x) = c + sum_j a_j x_j, sum x_j = 1,
    # so use first n coords as free variables + constant.
    n = pts.shape[1] - 1
    X = pts[:, :n]
    m = len(pts)
    c = np.zeros(n + 2); c[-1] = 1.0
    A = np.zeros((2 * m, n + 2)); b = np.zeros(2 * m)
    A[:m, 0] = 1; A[:m, 1:1 + n] = X; A[:m, -1] = -1; b[:m] = vals
    A[m:, 0] = -1; A[m:, 1:1 + n] = -X; A[m:, -1] = -1; b[m:] = -vals
    res = linprog(c, A_ub=A, b_ub=b, bounds=[(None, None)] * (n + 1) + [(0, None)],
                  method="highs")
    assert res.success, res.message
    return res.fun

# ---- reproduce the check1 random search to recover the best candidate ----
print("=== Delta_2: reproduce random search, keep best candidate ===")
N = 16
pts = grid_points_simplex(2, N)
p, q = pts[:, 0], pts[:, 1]
best = (0, None, None)
for trial in range(120):
    vals = (np.sin(2 * np.pi * (rng.random() * p + rng.random() * q) + rng.random() * 6)
            + 0.7 * np.cos(2 * np.pi * (rng.random() * p - rng.random() * q)))
    fi = LinearNDInterpolator(Delaunay(pts[:, :2]), vals)
    D = delta_of(fi, pts[:, :2], 3000, np.linspace(0, 1, 17))
    if D < 1e-9:
        continue
    E = E_of(pts, vals)
    ratio = E / D
    if ratio > best[0]:
        best = (ratio, trial, vals.copy())
print(f"best sampled ratio {best[0]:.4f} (trial {best[1]})")

# recompute the best candidate with a much denser Delta sample
vals = best[2]
fi = LinearNDInterpolator(Delaunay(pts[:, :2]), vals)
D_dense = delta_of(fi, pts[:, :2], 40000, np.linspace(0, 1, 33))
E = E_of(pts, vals)
print(f"best candidate, dense Delta: Delta={D_dense:.4f} E={E:.4f} ratio={E/D_dense:.4f}")
# also on a finer function grid (N=24) for E
pts_f = grid_points_simplex(2, 24)
fi24 = LinearNDInterpolator(Delaunay(pts[:, :2]), vals)
vals24 = fi24(pts_f[:, :2])
E24 = E_of(pts_f, vals24)
D24 = delta_of(fi24, pts_f[:, :2], 40000, np.linspace(0, 1, 33))
print(f"best candidate on N=24 grid: Delta={D24:.4f} E={E24:.4f} ratio={E24/D24:.4f}")

# ---- Delta_3 (tetrahedron): closed forms + random ----
print("\n=== Delta_3: closed forms + random ===")
N3 = 10
pts3 = grid_points_simplex(3, N3)
a, b, cc, d = pts3[:, 0], pts3[:, 1], pts3[:, 2], pts3[:, 3]
for name, v in [("purity", a**2 + b**2 + cc**2 + d**2),
                ("max-coord", np.maximum(np.maximum(a, b), np.maximum(cc, d))),
                ("tent", 1 - 2.0 * (np.maximum(np.maximum(a, b), np.maximum(cc, d)) - 0.25)),
                ("prod ab", a * b),
                ("a^2-b^2", a**2 - b**2)]:
    fi = LinearNDInterpolator(Delaunay(pts3[:, :3]), v)
    D = delta_of(fi, pts3[:, :3], 8000, np.linspace(0, 1, 17))
    E = E_of(pts3, v)
    print(f"  {name:12s} Delta={D:.4f} E={E:.4f} ratio={E/D:.4f}")
best3 = 0
for trial in range(40):
    v = (np.sin(2 * np.pi * (rng.random() * a + rng.random() * b) + rng.random() * 6)
         + 0.7 * np.cos(2 * np.pi * (rng.random() * cc - rng.random() * d)))
    fi = LinearNDInterpolator(Delaunay(pts3[:, :3]), v)
    D = delta_of(fi, pts3[:, :3], 4000, np.linspace(0, 1, 17))
    if D < 1e-9:
        continue
    E = E_of(pts3, v)
    best3 = max(best3, E / D)
print(f"  best random Delta_3 sampled ratio: {best3:.4f} (lower bound 1-1/4=0.75; "
      f"improved upper bound ceil(log2 16)=4)")
