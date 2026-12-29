#!/usr/bin/env python3
"""
Fixed exact feasibility probe.
We first lock a verified set of blocks that reproduce the known working
Phi (J=3/4, residuals zero) for f=-p²+pq+q², then free a few
off-diagonal entries from that verified base.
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
    n = M.rows
    for k in range(1, n+1):
        for idx in itertools.combinations(range(n), k):
            det = expand(M[list(idx), list(idx)].det())
            if det.is_number and det < 0:
                return False
    return True

# ---------- Verified construction that previously gave residuals = 0 ----------
def verified_phi_and_blocks():
    """Re-use the exact construction that succeeded in the sanity check."""
    # p² basis (will be swapped)
    Sp1 = outer([-1,1,0]); Sp2 = outer([0,1,0]); Sp3 = outer([0,1,0])
    Sq0p = outer([-R(1,2),1,0,0,0,0])
    # after conceptual swap for -p²:
    PhiP_p2 = expand(quad(v0, Sq0p))
    PhiQ_p2 = expand(p*quad(v,Sp1)+q*quad(v,Sp2)+(1-p-q)*quad(v,Sp3))
    # +pq
    A = outer([-R(1,2),1,0]); B = outer([0,1,0]); C = outer([-1,1,0])
    PhiP_pq = expand(p*quad(v,A)+q*quad(v,A)+(1-p-q)*quad(v,B))
    PhiQ_pq = expand(p*quad(v,C)+q*quad(v,B)+(1-p-q)*quad(v,A))
    # +q²
    Sp1q = outer([0,0,1]); Sp2q = outer([-1,0,1]); Sp3q = outer([0,0,1])
    Sq0q = outer([-R(1,2),0,1,0,0,0])
    PhiP_q2 = expand(p*quad(v,Sp1q)+q*quad(v,Sp2q)+(1-p-q)*quad(v,Sp3q))
    PhiQ_q2 = expand(quad(v0, Sq0q))

    PhiP = expand(PhiP_p2 + PhiP_pq + PhiP_q2)
    PhiQ = expand(PhiQ_p2 + PhiQ_pq + PhiQ_q2)
    J = expand(PhiP + PhiQ)

    # Corresponding blocks (for PSD testing of the base)
    # For the swapped p² part the original Q-block becomes a P-block and vice-versa
    blocks = {
        'S0P': Sq0p,
        'S1P': A,
        'S2P': A,
        'S3P': B,
        'S0Q': Sq0q,
        'S1Q': Sp1 + C,
        'S2Q': Sp2 + B,
        'S3Q': Sp3 + A,
    }
    return PhiP, PhiQ, J, blocks

def solve_stationarity(PhiP, PhiQ, f):
    etaP, etaQ, lam, mu = symbols('etaP etaQ lam mu')
    rP = expand(PhiP + etaP + lam*p + mu*q + f)
    rQ = expand(PhiQ + etaQ - lam*p - mu*q - f)
    eqs = []
    for poly in (rP, rQ):
        P = Poly(poly, p, q)
        for m in [1,p,q,p**2,p*q,q**2]:
            eqs.append(P.coeff_monomial(m))
    sol = solve(eqs, [etaP,etaQ,lam,mu], dict=True)
    return sol[0] if sol else None

if __name__ == "__main__":
    f = -p**2 + p*q + q**2
    print("=== Verified base certificate ===")
    PhiP, PhiQ, J, blocks = verified_phi_and_blocks()
    print(f"J = {J}")
    sol = solve_stationarity(PhiP, PhiQ, f)
    if sol:
        print("Stationarity solved.")
        print({str(k): sol[k] for k in sol})
        rP = expand(PhiP + sol[symbols('etaP')] + sol[symbols('lam')]*p
                    + sol[symbols('mu')]*q + f)
        rQ = expand(PhiQ + sol[symbols('etaQ')] - sol[symbols('lam')]*p
                    - sol[symbols('mu')]*q - f)
        print("Residuals zero:", rP==0 and rQ==0)
    else:
        print("Stationarity FAILED – aborting.")
        raise SystemExit(1)

    # PSD of the associated blocks
    psd = all(is_psd_exact(b) for b in blocks.values() if b != Matrix.zeros(*b.shape))
    print("Associated blocks PSD:", psd)

    # Now free a few off-diagonals from these blocks and re-evaluate
    print("\n=== Freeing off-diagonals from the verified base ===")
    free_indices = [
        ('S1P', 0, 2),
        ('S2P', 0, 2),
        ('S1Q', 1, 2),
    ]
    vals = [R(k,4) for k in range(-2,3)]
    improved = []
    feasible = 0
    for combo in itertools.product(vals, repeat=3):
        # Apply free values
        bl = {k: v.copy() for k,v in blocks.items()}
        for (name,i,j), val in zip(free_indices, combo):
            bl[name][i,j] = val
            bl[name][j,i] = val
        # Recompute Phi from the modified blocks
        PhiP2 = expand(p*quad(v,bl['S1P'])+q*quad(v,bl['S2P'])
                       +(1-p-q)*quad(v,bl['S3P'])+quad(v0,bl['S0P']))
        PhiQ2 = expand(p*quad(v,bl['S1Q'])+q*quad(v,bl['S2Q'])
                       +(1-p-q)*quad(v,bl['S3Q'])+quad(v0,bl['S0Q']))
        J2 = expand(PhiP2 + PhiQ2)
        sol2 = solve_stationarity(PhiP2, PhiQ2, f)
        if sol2 is None:
            continue
        # residual check
        rP = expand(PhiP2 + sol2[symbols('etaP')] + sol2[symbols('lam')]*p
                    + sol2[symbols('mu')]*q + f)
        rQ = expand(PhiQ2 + sol2[symbols('etaQ')] - sol2[symbols('lam')]*p
                    - sol2[symbols('mu')]*q - f)
        if rP != 0 or rQ != 0:
            continue
        # PSD
        if not all(is_psd_exact(b) for b in bl.values() if b != Matrix.zeros(*b.shape)):
            continue
        feasible += 1
        if J2 < R(3,4):
            improved.append((combo, J2, sol2))
            print(f"IMPROVED free={combo} J={J2}")
        elif combo == (0,0,0):
            print(f"Base recovered: J={J2}")

    print(f"\nFeasible points in grid: {feasible}")
    print(f"Improved (J<3/4): {len(improved)}")
    if not improved:
        print("No point with J < 3/4 found in this neighbourhood.")
    print("Done.")
