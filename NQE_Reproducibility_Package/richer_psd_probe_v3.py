#!/usr/bin/env python3
"""
Richer probe v3.
Start from the exact known constructive certificate (J=3/4) for
f = -p² + pq + q² and add a one-parameter family of additional
rank-one interactions controlled by a free rational ε.
Search ε for any feasible point with J < 3/4.
"""
import itertools
import sympy as s
from sympy import Matrix, Rational as R, expand, Poly

p, q = s.symbols('p q')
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

def known_blocks_and_phi():
    """Return the eight blocks and Phi of the known constructive certificate."""
    # -p² contribution (swapped p²)
    Sp1 = outer([-1,1,0]); Sp2 = outer([0,1,0]); Sp3 = outer([0,1,0])
    Sq0_p2 = outer([-R(1,2),1,0,0,0,0])
    # +pq
    A = outer([-R(1,2),1,0]); B = outer([0,1,0]); C = outer([-1,1,0])
    # +q²
    Sp1q = outer([0,0,1]); Sp2q = outer([-1,0,1]); Sp3q = outer([0,0,1])
    Sq0_q2 = outer([-R(1,2),0,1,0,0,0])

    # Assemble blocks (after the P↔Q swap for the p² part)
    S0P = Sq0_p2                 # original Sq0 moved to P
    S1P = A                      # from pq
    S2P = A
    S3P = B
    S0Q = Sq0_q2
    S1Q = Sp1 + C                # original Sp1 (from p²) + from pq
    S2Q = Sp2 + B
    S3Q = Sp3 + A

    # Actually recompute Phi from the blocks to stay consistent
    PhiP = expand(p*quad(v,S1P) + q*quad(v,S2P) + (1-p-q)*quad(v,S3P) + quad(v0,S0P))
    PhiQ = expand(p*quad(v,S1Q) + q*quad(v,S2Q) + (1-p-q)*quad(v,S3Q) + quad(v0,S0Q))
    blocks = {'S0P':S0P,'S1P':S1P,'S2P':S2P,'S3P':S3P,
              'S0Q':S0Q,'S1Q':S1Q,'S2Q':S2Q,'S3Q':S3Q}
    return PhiP, PhiQ, blocks

def add_perturbation(blocks, eps, vecP=None, vecQ=None):
    """Add ε * outer(vec) to selected blocks."""
    if vecP is None:
        vecP = Matrix([0,1,-1])   # a simple coupling vector
    if vecQ is None:
        vecQ = Matrix([0,1,-1])
    new = {k: v.copy() for k,v in blocks.items()}
    # Add to a couple of localizer blocks
    new['S1P'] = new['S1P'] + eps * outer(vecP)
    new['S2Q'] = new['S2Q'] + eps * outer(vecQ)
    # Keep S0 free of the perturbation for this first test
    return new

def phi_from_blocks(blocks):
    PhiP = expand(p*quad(v,blocks['S1P']) + q*quad(v,blocks['S2P'])
                  + (1-p-q)*quad(v,blocks['S3P']) + quad(v0,blocks['S0P']))
    PhiQ = expand(p*quad(v,blocks['S1Q']) + q*quad(v,blocks['S2Q'])
                  + (1-p-q)*quad(v,blocks['S3Q']) + quad(v0,blocks['S0Q']))
    return PhiP, PhiQ, expand(PhiP+PhiQ)

def solve_mult(PhiP, PhiQ, f):
    etaP, etaQ, lam, mu = s.symbols('etaP etaQ lam mu')
    rP = expand(PhiP + etaP + lam*p + mu*q + f)
    rQ = expand(PhiQ + etaQ - lam*p - mu*q - f)
    eqs = []
    for poly in (rP, rQ):
        P = Poly(poly, p, q)
        for m in [1,p,q,p**2,p*q,q**2]:
            eqs.append(P.coeff_monomial(m))
    sol = s.solve(eqs, [etaP,etaQ,lam,mu], dict=True)
    return sol[0] if sol else None

if __name__ == "__main__":
    f = -p**2 + p*q + q**2
    print("=== Richer probe v3: known point + one-parameter perturbation ===")
    PhiP0, PhiQ0, blocks0 = known_blocks_and_phi()
    J0 = expand(PhiP0 + PhiQ0)
    print(f"Base J = {J0}")
    sol0 = solve_mult(PhiP0, PhiQ0, f)
    print("Base residuals zero:", sol0 is not None)
    # PSD of base
    base_psd = all(is_psd_exact(b) for b in blocks0.values() if b != Matrix.zeros(*b.shape))
    print("Base PSD:", base_psd)

    # Now sweep ε
    print("\nSweeping ε ...")
    best = None
    for num in range(-8, 9):
        eps = R(num, 8)
        if eps == 0:
            continue
        bl = add_perturbation(blocks0, eps)
        # Quick PSD check
        if not all(is_psd_exact(b) for b in bl.values() if b != Matrix.zeros(*b.shape)):
            continue
        PhiP, PhiQ, J = phi_from_blocks(bl)
        sol = solve_mult(PhiP, PhiQ, f)
        if sol is None:
            continue
        # residuals already guaranteed by solve
        print(f"  ε={eps}  J={J}  PSD+stationarity OK")
        if best is None or J < best[0]:
            best = (J, eps)
    if best:
        print(f"\nBest improved (or equal) J found: {best[0]} at ε={best[1]}")
    else:
        print("\nNo other feasible point in the one-parameter family.")
        print("The known constructive point remains isolated under this perturbation.")
