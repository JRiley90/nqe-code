#!/usr/bin/env python3
"""
Richer structured Gram-block probe for f = -p² + pq + q².

Parameterization (low-dimensional, exact-rational):
  We keep the same localizer vectors that succeeded for the pure monomials
  and introduce a small number of free cross-term scales that couple them.
  Free parameters θ = (θ1, θ2, θ3, θ4) control the strength of
  additional rank-one and rank-two interactions.

  Stationarity residuals are solved exactly for the multipliers.
  All eight Gram blocks are tested for PSD via exact principal minors.
  We search a rational grid for any feasible point with J < 3/4.
"""
import itertools
import sympy as s
from sympy import Matrix, Rational as R, expand, Poly, gcd

p, q = s.symbols('p q')
v  = Matrix([1, p, q])
v0 = Matrix([1, p, q, p**2, p*q, q**2])

def outer(a):
    a = Matrix([R(x) if not isinstance(x, s.Expr) else x for x in a])
    return a * a.T

def quad(vv, M):
    return expand((Matrix(vv).T * M * Matrix(vv))[0])

def is_psd_exact(M):
    """Return True if all principal minors ≥ 0 (exact)."""
    n = M.rows
    for k in range(1, n+1):
        for idx in itertools.combinations(range(n), k):
            det = expand(M[list(idx), list(idx)].det())
            if det.is_number and det < 0:
                return False
            # for non-numeric try to decide
            try:
                if det < 0:
                    return False
            except TypeError:
                pass
    return True

def build_blocks(theta):
    """
    theta = (t1, t2, t3, t4)
    Construct 8 Gram blocks that can realise a range of quadratic forms
    near -p² + pq + q².
    """
    t1, t2, t3, t4 = [R(x) for x in theta]

    # --- P side (localizers 3×3) ---
    # Base vectors from successful constructions
    a = Matrix([-1, 1, 0])          # p²-type
    b = Matrix([0, 1, 0])
    c = Matrix([0, 0, 1])           # q²-type
    d = Matrix([-1, 0, 1])
    e = Matrix([-R(1,2), 1, 0])     # pq-type
    fvec = Matrix([-1, 1, 0])

    # Free combination: allow cross terms via additional outer products
    # and a controlled off-diagonal mixing term
    S1P = (t1 * outer(a) + t2 * outer(e) + t3 * outer(c)
           + t4 * (a*e.T + e*a.T)/2 )          # free cross
    S2P = (t1 * outer(b) + t2 * outer(e) + t3 * outer(d)
           + t4 * (b*e.T + e*b.T)/2 )
    S3P = (t1 * outer(b) + t2 * outer(b) + t3 * outer(c)
           + t4 * (b*c.T + c*b.T)/2 )
    S0P = Matrix.zeros(6)

    # --- Q side ---
    w1 = Matrix([-R(1,2), 1, 0, 0, 0, 0])
    w2 = Matrix([-R(1,2), 0, 1, 0, 0, 0])
    # richer S0Q
    S0Q = (t1 * outer(w1) + t3 * outer(w2)
           + t4 * (w1*w2.T + w2*w1.T)/2 )
    S1Q = (t2 * outer(fvec) + t4 * outer(e))
    S2Q = (t2 * outer(b)   + t4 * outer(e))
    S3Q = (t2 * outer(e)   + t3 * outer(c) + t4 * outer(b))

    # Assemble Phi
    PhiP = expand(
        p * quad(v, S1P) + q * quad(v, S2P) + (1-p-q) * quad(v, S3P)
        + quad(v0, S0P)
    )
    PhiQ = expand(
        p * quad(v, S1Q) + q * quad(v, S2Q) + (1-p-q) * quad(v, S3Q)
        + quad(v0, S0Q)
    )
    J = expand(PhiP + PhiQ)

    blocks = {
        'S0P': S0P, 'S1P': S1P, 'S2P': S2P, 'S3P': S3P,
        'S0Q': S0Q, 'S1Q': S1Q, 'S2Q': S2Q, 'S3Q': S3Q
    }
    return PhiP, PhiQ, J, blocks

def solve_multipliers(PhiP, PhiQ, f_target):
    """Solve the linear system for (ηP, ηQ, λ, μ) that make residuals vanish."""
    etaP, etaQ, lam, mu = s.symbols('etaP etaQ lam mu')
    rP = expand(PhiP + etaP + lam*p + mu*q + f_target)
    rQ = expand(PhiQ + etaQ - lam*p - mu*q - f_target)
    mons = [1, p, q, p**2, p*q, q**2]
    eqs = []
    for poly in (rP, rQ):
        P = Poly(poly, p, q)
        for m in mons:
            eqs.append(P.coeff_monomial(m))
    vars_ = [etaP, etaQ, lam, mu]
    sol = s.solve(eqs, vars_, dict=True)
    if not sol:
        return None
    return sol[0]

def evaluate_theta(theta, f_target=-p**2 + p*q + q**2):
    PhiP, PhiQ, J, blocks = build_blocks(theta)
    sol = solve_multipliers(PhiP, PhiQ, f_target)
    if sol is None:
        return None
    # Check that residuals are indeed zero
    rP = expand(PhiP + sol[s.symbols('etaP')] + sol[s.symbols('lam')]*p
                + sol[s.symbols('mu')]*q + f_target)
    rQ = expand(PhiQ + sol[s.symbols('etaQ')] - sol[s.symbols('lam')]*p
                - sol[s.symbols('mu')]*q - f_target)
    if rP != 0 or rQ != 0:
        return None
    Jval = expand(J)
    # PSD test on all blocks
    psd_ok = True
    for name, blk in blocks.items():
        if blk == Matrix.zeros(*blk.shape):
            continue
        if not is_psd_exact(blk):
            psd_ok = False
            break
    return {
        'theta': theta,
        'J': Jval,
        'multipliers': {str(k): v for k,v in sol.items()},
        'psd': psd_ok,
        'PhiP': PhiP,
        'PhiQ': PhiQ
    }

if __name__ == "__main__":
    print("=== Richer structured PSD probe (4 free parameters) ===")
    print("Target f = -p² + pq + q²")
    # Rational grid for the four parameters
    vals = [R(i,4) for i in range(-4, 9)]   # -1 .. 2 in steps of 1/4
    # To keep runtime modest we sample a subset + some systematic lines
    grid = list(itertools.product(vals, repeat=4))
    # Prioritise a neighbourhood of the known constructive point
    # (the pure rank-one combination corresponds roughly to t1≈1, t2≈1, t3≈1, t4≈0)
    print(f"Full grid size {len(grid)}; evaluating a focused subset + random sample ...")

    # Focused: fix three parameters near the constructive regime, vary the fourth
    focused = []
    for t4 in vals:
        focused.append((R(1), R(1), R(1), t4))
        focused.append((R(1), R(1), R(0), t4))
        focused.append((R(1), R(0), R(1), t4))
        focused.append((R(0), R(1), R(1), t4))
    # Add a few pure negative / mixed
    for t1 in [R(-1), R(-R(1,2)), R(0), R(1,2), R(1)]:
        for t2 in [R(0), R(1,2), R(1)]:
            for t3 in [R(0), R(1)]:
                for t4 in [R(-R(1,2)), R(0), R(1,2)]:
                    focused.append((t1, t2, t3, t4))

    # Deduplicate
    focused = list(dict.fromkeys(focused))
    print(f"Evaluating {len(focused)} focused points ...")

    feasible_below = []
    feasible_any = []
    best_J = None
    for th in focused:
        res = evaluate_theta(th)
        if res is None:
            continue
        if res['psd']:
            feasible_any.append(res)
            Jv = res['J']
            if best_J is None or Jv < best_J:
                best_J = Jv
            if Jv < R(3,4):
                feasible_below.append(res)
                print(f"  *** J < 3/4 FOUND: theta={th}  J={Jv}")
            elif Jv == R(3,4):
                pass  # expected
            else:
                # larger than constructive – less interesting
                pass

    print("\n=== Summary ===")
    print(f"Feasible points found: {len(feasible_any)}")
    print(f"Feasible with J < 3/4: {len(feasible_below)}")
    if best_J is not None:
        print(f"Best feasible J in this family: {best_J}")
    if feasible_below:
        print("Improved certificates:")
        for r in feasible_below:
            print(r['theta'], r['J'], r['multipliers'])
    else:
        print("No improvement below 3/4 inside the tested richer family.")
        print("The additional cross-term parameters did not yield a tighter dual bound under exact PSD.")
    print("Done.")
