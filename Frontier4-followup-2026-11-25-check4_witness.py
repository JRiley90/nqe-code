"""Frontier 4 follow-up — verification of the new analytic claims (25 Nov 2026).
(a) Uniform O(d^2) constant: max over d>=2 of ceil(2 log2 d)/sqrt(d).
(b) Entropy-difference witness f(rho) = S_Z(rho) - S_X(rho) on D_3:
    analytic claims: Delta(f) = log 2, E(f) = log 3, ratio = log2(3) ~ 1.585.
    Check numerically by sampling states/segments.
    S_Z = Shannon entropy of the diagonal in the Z basis;
    S_X = Shannon entropy of the diagonal in the Fourier (X) basis.
"""
import numpy as np

rng = np.random.default_rng(4242)

# ---------- (a) uniform constant ----------
print("=== (a) operator O(d^2) constant ===")
ratios = []
for d in range(2, 5000):
    s = int(np.ceil(2 * np.log2(d)))
    ratios.append((s / np.sqrt(d), d, s))
ratios.sort(reverse=True)
print("max ceil(2log2 d)/sqrt(d) over d=2..4999:")
for r, d, s in ratios[:5]:
    print(f"  d={d}: ceil(2log2 d)={s}, ratio={r:.4f}")
print(f"  -> C_d^op,1 <= d^(3/2)*ceil(2log2 d) <= {ratios[0][0]:.3f} d^2 for all d>=2")
print("  improved bounds table:")
for d in range(2, 9):
    s = int(np.ceil(2 * np.log2(d)))
    print(f"  d={d}: scalar <= {s} (was {d*d-1}); "
          f"operator <= {d**1.5 * s:.2f} (was {d**1.5 * (d*d-1):.2f}); "
          f"(5/2)d^2 = {2.5 * d * d:.1f}")

# ---------- (b) entropy-difference witness on D_3 ----------
print("\n=== (b) entropy-difference witness on D_3 ===")
d = 3
# Fourier basis (X basis): columns of F
F = np.array([[np.exp(2j * np.pi * i * j / 3) for j in range(3)] for i in range(3)]) / np.sqrt(3)

def shannon(p):
    p = np.real(p)
    p = p[p > 1e-15]
    return float(-np.sum(p * np.log(p)))

def SZ(rho):
    return shannon(np.diag(rho))

def SX(rho):
    # diagonal in Fourier basis: diag(F^dagger rho F)
    return shannon(np.diag(F.conj().T @ rho @ F))

def f(rho):
    return SZ(rho) - SX(rho)

def random_rho():
    u = rng.random()
    if u < 0.3:
        v = rng.normal(size=3) + 1j * rng.normal(size=3)
        v /= np.linalg.norm(v)
        return np.outer(v, v.conj())
    if u < 0.55:
        p = rng.random(3); p /= p.sum()
        return np.diag(p)
    X = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    W = X @ X.conj().T
    return W / np.trace(W)

states = [random_rho() for _ in range(3000)]
# add structured states: Z-pure, X-pure, maximally mixed, mixtures
for i in range(3):
    e = np.zeros(3); e[i] = 1
    states.append(np.outer(e, e.conj()))
    states.append(np.outer(F[:, i], F[:, i].conj()))
states.append(np.eye(3) / 3)
fvals = np.array([f(R) for R in states])
print(f"f range on sample: [{fvals.min():.4f}, {fvals.max():.4f}] "
      f"(analytic [-log3, log3] = [{-np.log(3):.4f}, {np.log(3):.4f}])")
# f at I/3 and at X/Z pure states
print(f"f(I/3) = {f(np.eye(3)/3):.6f} (expect 0)")
print(f"f(|0><0|) = {f(np.diag([1,0,0])):.6f} (expect -log3 = {-np.log(3):.4f})")
print(f"f(F|0>) = {f(np.outer(F[:,0], F[:,0].conj())):.6f} (expect +log3)")

# Delta(f) by sampling segments
best = 0.0
worst = None
lams = np.linspace(0, 1, 21)
idx = rng.integers(0, len(states), size=(8000, 2))
for lam in lams:
    for a, b in idx[:2000]:
        mid = lam * states[a] + (1 - lam) * states[b]
        defect = abs(f(mid) - (lam * fvals[a] + (1 - lam) * fvals[b]))
        if defect > best:
            best, worst = defect, (lam, a, b)
print(f"sampled Delta(f) = {best:.4f} (analytic claim log 2 = {np.log(2):.4f})")
# targeted: segment between two Z-pure states (defect should be log 2)
rho0 = np.diag([1, 0, 0]); rho1 = np.diag([0, 1, 0])
mid = 0.5 * rho0 + 0.5 * rho1
print(f"Z-pure segment defect at lam=1/2: "
      f"{abs(f(mid) - 0.5*f(rho0) - 0.5*f(rho1)):.6f} (expect log 2)")
# E(f) via LP over affine a(rho) = c + Tr(H rho), H traceless Hermitian.
# Use Gell-Mann coords as in check3.
from scipy.optimize import linprog
GM = []
for i, j in [(0, 1), (0, 2), (1, 2)]:
    M = np.zeros((3, 3), dtype=complex); M[i, j] = M[j, i] = 1
    GM.append(M / np.sqrt(2))
for i, j in [(0, 1), (0, 2), (1, 2)]:
    M = np.zeros((3, 3), dtype=complex); M[i, j] = -1j; M[j, i] = 1j
    GM.append(M / np.sqrt(2))
GM.append(np.diag([1, -1, 0]).astype(complex) / np.sqrt(2))
GM.append(np.diag([1, 1, -2]).astype(complex) / np.sqrt(6))
B = np.array([[np.real(np.trace(R @ G)) for G in GM] for R in states])
m = len(states)
c = np.zeros(10); c[-1] = 1.0
A = np.zeros((2 * m, 10)); bb = np.zeros(2 * m)
A[:m, 0] = 1; A[:m, 1:9] = B; A[:m, -1] = -1; bb[:m] = fvals
A[m:, 0] = -1; A[m:, 1:9] = -B; A[m:, -1] = -1; bb[m:] = -fvals
res = linprog(c, A_ub=A, b_ub=bb, bounds=[(None, None)] * 9 + [(0, None)], method="highs")
print(f"sampled E(f) = {res.fun:.4f} (analytic claim log 3 = {np.log(3):.4f})")
print(f"sampled ratio E/Delta = {res.fun / best:.4f} "
      f"(analytic log2(3) = {np.log2(3):.4f})")
