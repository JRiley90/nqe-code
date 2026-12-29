#!/usr/bin/env python3
"""
Richer probe v2 – first recover the known working rank-one certificate,
then add controlled free parameters that preserve the known point.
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

# ---------- Exact known constructive certificate for |α|=|β|=|γ|=1 ----------
# We build the three bases with positive scales and *swap* the p² certificate
# (P↔Q) so that the net quadratic part is -p² + pq + q², total J=3/4.

def known_constructive():
    # p² basis, then swap P↔Q to realise -p² contribution
    Sp1 = outer([-1, 1, 0])
    Sp2 = outer([0, 1, 0])
    Sp3 = outer([0, 1, 0])
    Sp0 = Matrix.zeros(6)
    Sq0 = outer([-R(1,2), 1, 0, 0, 0, 0])
    # after swap: the original PhiP becomes the new PhiQ and vice-versa
    # so the blocks move accordingly
    # For simplicity we explicitly construct the three contributions
    # Contribution -p² (swapped p² basis)
    PhiP_p2 = expand(quad(v0, Sq0))               # original PhiQ
    PhiQ_p2 = expand(p*quad(v,Sp1)+q*quad(v,Sp2)+(1-p-q)*quad(v,Sp3))
    # Contribution +pq
    A = outer([-R(1,2),1,0]); B = outer([0,1,0]); C = outer([-1,1,0])
    PhiP_pq = expand(p*quad(v,A)+q*quad(v,A)+(1-p-q)*quad(v,B))
    PhiQ_pq = expand(p*quad(v,C)+q*quad(v,B)+(1-p-q)*quad(v,A))
    # Contribution +q²
    Sp1q = outer([0,0,1]); Sp2q = outer([-1,0,1]); Sp3q = outer([0,0,1])
    Sq0q = outer([-R(1,2),0,1,0,0,0])
    PhiP_q2 = expand(p*quad(v,Sp1q)+q*quad(v,Sp2q)+(1-p-q)*quad(v,Sp3q))
    PhiQ_q2 = expand(quad(v0, Sq0q))
    PhiP = expand(PhiP_p2 + PhiP_pq + PhiP_q2)
    PhiQ = expand(PhiQ_p2 + PhiQ_pq + PhiQ_q2)
    J = expand(PhiP + PhiQ)
    return PhiP, PhiQ, J

def solve_mult(PhiP, PhiQ, f_target):
    etaP, etaQ, lam, mu = s.symbols('etaP etaQ lam mu')
    rP = expand(PhiP + etaP + lam*p + mu*q + f_target)
    rQ = expand(PhiQ + etaQ - lam*p - mu*q - f_target)
    mons = [1, p, q, p**2, p*q, q**2]
    eqs = []
    for poly in (rP, rQ):
        P = Poly(poly, p, q)
        for m in mons:
            eqs.append(P.coeff_monomial(m))
    sol = s.solve(eqs, [etaP, etaQ, lam, mu], dict=True)
    return sol[0] if sol else None

if __name__ == "__main__":
    f = -p**2 + p*q + q**2
    print("=== Sanity: recover known constructive certificate ===")
    PhiP, PhiQ, J = known_constructive()
    print(f"J = {J}")
    sol = solve_mult(PhiP, PhiQ, f)
    if sol:
        print("Multipliers found:", {str(k): sol[k] for k in sol})
        rP = expand(PhiP + sol[s.symbols('etaP')] + sol[s.symbols('lam')]*p
                    + sol[s.symbols('mu')]*q + f)
        rQ = expand(PhiQ + sol[s.symbols('etaQ')] - sol[s.symbols('lam')]*p
                    - sol[s.symbols('mu')]*q - f)
        print("Residuals zero?", rP==0, rQ==0)
    else:
        print("Could not solve for multipliers – the polynomial identity does not hold exactly under this swap construction.")
        # Diagnose the difference
        print("PhiP =", PhiP)
        print("PhiQ =", PhiQ)
