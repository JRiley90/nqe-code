"""Frontier 4 follow-up — D_3 scalar functions of rho, and diagonal
operator-valued maps (evidence only, not proofs).
Scalar: sample density matrices rho in D_3; f(rho) closed forms.
  Delta sampled over pairs/lambda; E via LP over affine a(rho)=c+Tr(H rho),
  H Hermitian traceless (8 real params, Gell-Mann basis).
Diagonal operator: T(diag p) = diag(t(p)), t: Delta_2 -> R^3.
  Delta(T) = sup over segments of ||defect||_1 (sampled);
  E(T) = min over affine a: Delta_2 -> R^3 of sup_p ||t(p)-a(p)||_1 (LP).
"""
import numpy as np
from scipy.optimize import linprog

rng = np.random.default_rng(777)

# ---------- Gell-Mann basis (traceless Hermitian 3x3), HS-orthonormal-ish ----------
def gell_mann():
    E = np.zeros((3, 3), dtype=complex)
    basis = []
    # symmetric
    for i, j in [(0, 1), (0, 2), (1, 2)]:
        M = np.zeros((3, 3), dtype=complex); M[i, j] = M[j, i] = 1
        basis.append(M / np.sqrt(2))
    # antisymmetric
    for i, j in [(0, 1), (0, 2), (1, 2)]:
        M = np.zeros((3, 3), dtype=complex); M[i, j] = -1j; M[j, i] = 1j
        basis.append(M / np.sqrt(2))
    # diagonal
    M = np.diag([1, -1, 0]).astype(complex); basis.append(M / np.sqrt(2))
    M = np.diag([1, 1, -2]).astype(complex); basis.append(M / np.sqrt(6))
    return basis

GM = gell_mann()

def bloch(rho):
    return np.array([np.real(np.trace(rho @ G)) for G in GM])

def random_rho():
    # Hilbert-Schmidt random state, plus pure states and diagonal states
    u = rng.random()
    if u < 0.35:
        v = rng.normal(size=3) + 1j * rng.normal(size=3)
        v /= np.linalg.norm(v)
        return np.outer(v, v.conj())
    if u < 0.6:
        p = rng.random(3); p /= p.sum()
        return np.diag(p)
    X = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    W = X @ X.conj().T
    return W / np.trace(W)

def scalar_E(rhos, vals):
    """min over affine a(rho)=c+Tr(H rho) of max |f-a|; LP over sample."""
    B = np.array([bloch(r) for r in rhos])  # (m,8)
    m = len(rhos)
    c = np.zeros(10); c[-1] = 1.0
    A = np.zeros((2 * m, 10)); b = np.zeros(2 * m)
    A[:m, 0] = 1; A[:m, 1:9] = B; A[:m, -1] = -1; b[:m] = vals
    A[m:, 0] = -1; A[m:, 1:9] = -B; A[m:, -1] = -1; b[m:] = -vals
    res = linprog(c, A_ub=A, b_ub=b, bounds=[(None, None)] * 9 + [(0, None)], method="highs")
    assert res.success, res.message
    return res.fun

def scalar_Delta(rhos, fvals, n_pairs=6000, lams=np.linspace(0, 1, 13)):
    idx = rng.integers(0, len(rhos), size=(n_pairs, 2))
    best = 0.0
    for lam in lams:
        # f(lam rho + (1-lam) sigma) needs f evaluated at midpoints: recompute
        # from the closed form via a callback stored in fvals? Instead we
        # evaluate f on the fly using the global FUNC.
        mids = [lam * rhos[i] + (1 - lam) * rhos[j] for i, j in idx]
        fm = np.array([FUNC(R) for R in mids])
        d = np.max(np.abs(fm - (lam * fvals[idx[:, 0]] + (1 - lam) * fvals[idx[:, 1]])))
        best = max(best, float(d))
    return best

print("=== D_3 scalar functions of rho ===")
rhos = [random_rho() for _ in range(400)]
funcs = {
    "purity Tr rho^2": lambda R: np.real(np.trace(R @ R)),
    "lambda_min * 3": lambda R: 3 * np.min(np.linalg.eigvalsh(R)),
    "Tr rho^3": lambda R: np.real(np.trace(R @ R @ R)),
    "von Neumann S": lambda R: float(-sum(ev * np.log(ev) for ev in np.linalg.eigvalsh(R) if ev > 1e-12)),
    "Tr rho^2 - (Tr rho^3)": lambda R: np.real(np.trace(R @ R) - np.trace(R @ R @ R)),
}
for name, fn in funcs.items():
    FUNC = fn
    vals = np.array([fn(R) for R in rhos])
    D = scalar_Delta(rhos, vals)
    E = scalar_E(rhos, vals)
    print(f"  {name:28s} Delta~{D:.4f} E~{E:.4f} E/Delta~{E/D:.4f}  (exact purity ratio 2/3)")

# ---------- diagonal operator-valued maps ----------
print("\n=== diagonal operator-valued T on Delta_2 ===")
def grid2(N):
    pts = []
    for i in range(N + 1):
        for j in range(N + 1 - i):
            pts.append((i / N, j / N))
    return np.array(pts)

pts = grid2(12)
p, q = pts[:, 0], pts[:, 1]
r = 1 - p - q

def op_Delta(tvals, n_pairs=4000, lams=np.linspace(0, 1, 9)):
    # tvals: (m,3); defect measured in l1 over the 3 coords.
    # midpoints: use PL interpolation via barycentric nearest triangle is
    # heavy; approximate by restricting to pairs whose midpoint is on-grid
    # (lam=1/2, points with even index sums) plus lam grid on grid points.
    # Simpler robust approach: evaluate t at midpoints by linear
    # interpolation on the triangulation (scipy).
    from scipy.spatial import Delaunay
    from scipy.interpolate import LinearNDInterpolator
    interps = [LinearNDInterpolator(Delaunay(pts), tvals[:, k]) for k in range(3)]
    idx = rng.integers(0, len(pts), size=(n_pairs, 2))
    X, Y = pts[idx[:, 0]], pts[idx[:, 1]]
    best = 0.0
    for lam in lams:
        mid = lam * X + (1 - lam) * Y
        fm = np.column_stack([ip(mid) for ip in interps])
        defect = np.nansum(np.abs(fm - (lam * tvals[idx[:, 0]] + (1 - lam) * tvals[idx[:, 1]])), axis=1)
        best = max(best, float(np.nanmax(defect)))
    return best

def op_E(tvals):
    # min over affine a(p,q)=c + u p + v q (each in R^3) of sup ||t-a||_1.
    # LP: vars c(3), u(3), v(3), s(m); minimise max s_i... use sum? No:
    # minimise t with ||t_i - a_i||_1 <= t for all i: aux y(i,k)>=|...|.
    m = len(pts)
    # vars: c0..2, u0..2, v0..2 (9), y (3m), t (1)
    nvar = 9 + 3 * m + 1
    cvec = np.zeros(nvar); cvec[-1] = 1.0
    rows = []; rhs = []
    # y_ik >= (t-a)_ik and y_ik >= -(t-a)_ik
    for i in range(m):
        for k in range(3):
            row = np.zeros(nvar)
            # (t-a)_ik = tvals[i,k] - (c_k + u_k p_i + v_k q_i)
            row[k] = -1; row[3 + k] = -pts[i, 0]; row[6 + k] = -pts[i, 1]
            row[9 + 3 * i + k] = -1
            rows.append(row); rhs.append(-tvals[i, k])
            row2 = np.zeros(nvar)
            row2[k] = 1; row2[3 + k] = pts[i, 0]; row2[6 + k] = pts[i, 1]
            row2[9 + 3 * i + k] = -1
            rows.append(row2); rhs.append(tvals[i, k])
    # sum_k y_ik <= t
    for i in range(m):
        row = np.zeros(nvar)
        for k in range(3):
            row[9 + 3 * i + k] = 1
        row[-1] = -1
        rows.append(row); rhs.append(0.0)
    res = linprog(cvec, A_ub=np.array(rows), b_ub=np.array(rhs),
                  bounds=[(None, None)] * 9 + [(0, None)] * (3 * m + 1), method="highs")
    assert res.success, res.message
    return res.fun

def report_op(name, tvals):
    D = op_Delta(tvals)
    E = op_E(tvals)
    print(f"  {name:34s} Delta~{D:.4f} E~{E:.4f} E/Delta~{E/D:.4f}")
    return E / D

# t(p) = (p^2, q^2, r^2) etc. (diagonal purity-like map)
report_op("T=diag(p^2,q^2,r^2)", np.column_stack([p**2, q**2, r**2]))
report_op("T=diag(p,q,r) (affine, ratio 0)", np.column_stack([p, q, r]))
report_op("T=diag(p^2,0,0)", np.column_stack([p**2, np.zeros_like(p), np.zeros_like(p)]))
report_op("T=diag(max-coord,0,0)", np.column_stack([np.maximum(np.maximum(p, q), r), np.zeros_like(p), np.zeros_like(p)]))
report_op("T=diag(sin3p,cos3q,0)", np.column_stack([np.sin(3 * p), np.cos(3 * q), np.zeros_like(p)]))
best = 0
for trial in range(12):
    tvals = np.column_stack([
        np.sin(2 * np.pi * (rng.random() * p + rng.random() * q) + rng.random() * 6),
        np.cos(2 * np.pi * (rng.random() * p - rng.random() * q) + rng.random() * 6),
        np.sin(2 * np.pi * (rng.random() * p + rng.random() * q) + rng.random() * 6)])
    D = op_Delta(tvals, n_pairs=2000)
    if D < 1e-9:
        continue
    E = op_E(tvals)
    best = max(best, E / D)
print(f"  best random diagonal-operator sampled ratio: {best:.4f} "
      f"(old proved upper bound 24*sqrt(3)=41.57; new bound below)")
