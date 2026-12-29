#!/usr/bin/env python3
"""
Exact-rational feasibility probe over free off-diagonal entries
in the 3×3 localizer blocks, anchored at the known J=3/4 certificate
for the non-symmetric target f = -p² + pq + q².

We free a handful of symmetric off-diagonal parameters, re-solve the
stationarity linear system over Q, evaluate the resulting J = -ηP-ηQ,
and test all principal minors of the eight Gram blocks exactly.
"""
import itertools
import sympy as s
from sympy import Matrix, Rational as R, expand, Poly, symbols, solve

p, q = symbols('p q')
v  = Matrix([1, p, q])
v0 = Matrix([1, p, q, p**2, p*q, q**2])

def outer(a):
    a = Matrix(a)
    return a * a.T

def quad(vv, M):
    return expand((Matrix(vv).T * M * Matrix(vv))[0])

def is_psd_exact(M):
    """All principal minors ≥ 0 over Q."""
    n = M.rows
    for k in range(1, n+1):
        for idx in itertools.combinations(range(n), k):
            det = expand(M[list(idx), list(idx)].det())
            if det.is_number and det < 0:
                return False
    return True

# ---------- Known working certificate (verified earlier) ----------
# We reconstruct the blocks that realise the known Phi with J=3/4.
# From the successful v2 sanity check the multipliers are known;
# we rebuild consistent 3×3 blocks that produce the correct quadratic form.

def base_blocks():
    """Return a set of 3×3 / 6×6 blocks that realise the known certificate."""
    # Using the explicit constructions that previously gave residuals zero.
    # -p² contribution (swapped)
    Sp1 = outer([-1, 1, 0])
    Sp2 = outer([0, 1, 0])
    Sp3 = outer([0, 1, 0])
    Sq0_p2 = outer([-R(1,2), 1, 0, 0, 0, 0])
    # +pq
    A = outer([-R(1,2), 1, 0])
    B = outer([0, 1, 0])
    C = outer([-1, 1, 0])
    # +q²
    Sp1q = outer([0, 0, 1])
    Sp2q = outer([-1, 0, 1])
    Sp3q = outer([0, 0, 1])
    Sq0_q2 = outer([-R(1,2), 0, 1, 0, 0, 0])

    # After the conceptual P↔Q swap for the p² part we place:
    S0P = Sq0_p2
    S1P = A.copy()
    S2P = A.copy()
    S3P = B.copy()
    S0Q = Sq0_q2
    S1Q = (Sp1 + C).copy()
    S2Q = (Sp2 + B).copy()
    S3Q = (Sp3 + A).copy()

    blocks = {
        'S0P': S0P, 'S1P': S1P, 'S2P': S2P, 'S3P': S3P,
        'S0Q': S0Q, 'S1Q': S1Q, 'S2Q': S2Q, 'S3Q': S3Q
    }
    return blocks

def phi_from_blocks(blocks):
    PhiP = expand(
        p*quad(v, blocks['S1P']) + q*quad(v, blocks['S2P'])
        + (1-p-q)*quad(v, blocks['S3P']) + quad(v0, blocks['S0P'])
    )
    PhiQ = expand(
        p*quad(v, blocks['S1Q']) + q*quad(v, blocks['S2Q'])
        + (1-p-q)*quad(v, blocks['S3Q']) + quad(v0, blocks['S0Q'])
    )
    return PhiP, PhiQ, expand(PhiP + PhiQ)

def free_off_diagonals(blocks, free_params):
    """
    free_params = dict of (block_name, i, j) -> symbol/value
    Only upper-triangle off-diagonals of the 3×3 blocks are freed.
    """
    new = {k: v.copy() for k, v in blocks.items()}
    for (name, i, j), val in free_params.items():
        if name not in new or new[name].rows != 3:
            continue
        new[name][i, j] = val
        new[name][j, i] = val
    return new

def solve_stationarity(PhiP, PhiQ, f_target):
    etaP, etaQ, lam, mu = symbols('etaP etaQ lam mu')
    rP = expand(PhiP + etaP + lam*p + mu*q + f_target)
    rQ = expand(PhiQ + etaQ - lam*p - mu*q - f_target)
    eqs = []
    for poly in (rP, rQ):
        P = Poly(poly, p, q)
        for m in [1, p, q, p**2, p*q, q**2]:
            eqs.append(P.coeff_monomial(m))
    sol = solve(eqs, [etaP, etaQ, lam, mu], dict=True)
    return sol[0] if sol else None

def evaluate_free(free_vals, f_target=-p**2 + p*q + q**2):
    """
    free_vals: list/tuple of rational values for the chosen free entries.
    Returns a dict with J, PSD flag, multipliers if successful.
    """
    base = base_blocks()
    # We free three carefully chosen off-diagonals that vanish in the base
    # (so the known point is recovered when they are zero).
    # Indices: (block, row, col)
    free_names = [
        ('S1P', 0, 2),   # a coupling that is zero in base A
        ('S2P', 0, 2),
        ('S1Q', 1, 2),
    ]
    free_params = {}
    for (name, i, j), val in zip(free_names, free_vals):
        free_params[(name, i, j)] = R(val)

    bl = free_off_diagonals(base, free_params)
    PhiP, PhiQ, J = phi_from_blocks(bl)
    sol = solve_stationarity(PhiP, PhiQ, f_target)
    if sol is None:
        return {'feasible': False, 'reason': 'stationarity_fail'}

    # Check residuals explicitly
    etaP = sol[symbols('etaP')]
    etaQ = sol[symbols('etaQ')]
    lam  = sol[symbols('lam')]
    mu   = sol[symbols('mu')]
    rP = expand(PhiP + etaP + lam*p + mu*q + f_target)
    rQ = expand(PhiQ + etaQ - lam*p - mu*q - f_target)
    if rP != 0 or rQ != 0:
        return {'feasible': False, 'reason': 'residual_nonzero'}

    # PSD
    psd = True
    for name, blk in bl.items():
        if blk == Matrix.zeros(*blk.shape):
            continue
        if not is_psd_exact(blk):
            psd = False
            break

    Jval = expand(J)
    # Note: J = PhiP+PhiQ; under stationarity this equals -etaP-etaQ
    return {
        'feasible': psd,
        'J': Jval,
        'etaP': etaP,
        'etaQ': etaQ,
        'lam': lam,
        'mu': mu,
        'free_vals': free_vals,
        'psd': psd
    }

if __name__ == "__main__":
    print("=== Exact feasibility probe: free off-diagonals in 3×3 blocks ===")
    print("Target: f = -p² + pq + q²   |   Anchor: known J=3/4 certificate")
    # First recover the base point (all free = 0)
    res0 = evaluate_free([0, 0, 0])
    print(f"\nBase point (free=0): feasible={res0.get('feasible')}  J={res0.get('J')}")
    if res0.get('feasible'):
        print(f"  multipliers: etaP={res0['etaP']}, etaQ={res0['etaQ']}, λ={res0['lam']}, μ={res0['mu']}")

    # Rational grid on the three free entries
    vals = [R(k, 4) for k in range(-3, 4)]   # -3/4 ... 3/4
    print(f"\nScanning {len(vals)**3} rational points on free off-diagonals ...")
    improved = []
    feasible_count = 0
    best_J = None
    for combo in itertools.product(vals, repeat=3):
        if combo == (0, 0, 0):
            continue
        res = evaluate_free(combo)
        if res.get('feasible'):
            feasible_count += 1
            Jv = res['J']
            if best_J is None or Jv < best_J:
                best_J = Jv
            if Jv < R(3, 4):
                improved.append(res)
                print(f"  IMPROVED  free={combo}  J={Jv}")
    print(f"\n=== Summary ===")
    print(f"Feasible points (excluding base): {feasible_count}")
    print(f"Points with J < 3/4: {len(improved)}")
    if best_J is not None:
        print(f"Best feasible J encountered: {best_J}")
    if not improved:
        print("No improvement below 3/4 found in this 3-parameter off-diagonal slice.")
        print("The known constructive point remains the best feasible certificate inside the tested neighbourhood.")
    print("Done.")
