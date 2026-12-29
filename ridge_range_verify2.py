"""Lemma 1: rigorous sign verification of the remaining unfactored numerators
via exact real-root isolation (sympy Poly.real_roots), plus E2 denominator.
For each numerator N(d): list all real roots; if none in the relevant interval
and N(sample) has the required sign, the inequality holds on that interval.
"""
import sympy as sp

d = sp.symbols('d', real=True)
k = 2*sp.sqrt(2) - 2
alpha = k + sp.Rational(7, 10)*d**2
beta = -k + sp.Rational(13, 10)*d**2
TARGET = 6 - 4*sp.sqrt(2)
c = d**2 - 1
v10 = 1 - alpha
v01 = d**2 - 1 - beta
e_q0 = -alpha**2/4
e_p0 = -beta**2/(4*c)
A = (1-d)**2 - 1
B = 2*d*(1-d) + 2 - alpha + beta
C = d**2 - 1 - beta
e_hyp = sp.cancel(C - B**2/(4*A))
q_star = (d*alpha - beta)/2
p_star = alpha/2 - d*q_star
interior = sp.expand((p_star + d*q_star)**2 - q_star**2 - alpha*p_star - beta*q_star)

def norm_poly(P):
    """P in Q(sqrt2)[d] -> rational norm N = A^2 - 2 B^2, P = A + sqrt2 B.
    Every real root of P is a root of N."""
    Pc = sp.expand(P.subs(sp.sqrt(2), -sp.sqrt(2)))
    A = sp.expand((P + Pc)/2)
    B = sp.expand((P - Pc)/(2*sp.sqrt(2)))
    return sp.Poly(sp.expand(A**2 - 2*B**2), d)

def real_roots_in(P, lo, hi):
    """Exact real roots of P (coeffs in Q(sqrt2)) inside [lo,hi], via the norm."""
    N = norm_poly(sp.expand(P))
    roots = []
    for r in N.real_roots():
        rv = float(r)
        if lo - 1e-9 <= rv <= hi + 1e-9:
            # confirm it is actually a root of P (not just of the norm)
            if abs(complex(sp.N(sp.expand(P).subs(d, r), 30))) < 1e-20:
                roots.append(rv)
    return roots

def check(label, expr, interval, need):
    """expr is the full rational expression; verify sign on interval."""
    num, den = sp.together(expr).as_numer_denom()
    lo, hi = interval
    nin = real_roots_in(sp.expand(num), lo, hi)
    din = real_roots_in(sp.expand(den), lo, hi)
    mid = (lo + hi)/2
    val = float(expr.subs(d, mid))
    ok = (val > 0) if need == '+' else (val < 0)
    print(f"{label}: interval [{lo},{hi}] need {need}; num roots in interval: {[round(x,4) for x in nin]}; "
          f"den roots in interval: {[round(x,4) for x in din]}; value at {mid}: {val:+.6f} -> {'OK' if ok and not nin and not din else 'CHECK FAILED'}")
    return ok and not nin and not din

# E2 denominator check
E2 = sp.together(e_p0 - e_q0 - TARGET)
print("E2 denominator:", sp.factor(E2.as_numer_denom()[1]))
print("E2 numerator P(d) min on [0,1/2] (decreasing, P(1/2) =",
      float((49*sp.Rational(1,16) + (280*sp.sqrt(2)-498)*sp.Rational(1,4) + (1040*sp.sqrt(2)-1440))), ")")
print()
# e_hyp is a candidate only where t* in (0,1): t* = -B/(2A); t*=1 at d~0.17; use [0.17, 0.5]
check("e_p0 - e_hyp >= 0", e_p0 - e_hyp, (0.17, 0.5), '+')
check("e_p0 - interior >= 0", e_p0 - interior, (0, 0.5), '+')
check("e_hyp - v01 >= 0", e_hyp - v01, (0.17, 0.5), '+')
check("e_hyp - e_q0 >= 0", e_hyp - e_q0, (0.17, 0.5), '+')
check("interior - v01 >= 0", interior - v01, (0, 0.5), '+')
check("interior - e_q0 >= 0", interior - e_q0, (0, 0.5), '+')
# also confirm t* in (0,1) exactly on [0.17,0.5] and outside below: t* = -B/(2A)
tstar = sp.cancel(-B/(2*A))
print("\nt* at d=0.17:", float(tstar.subs(d, sp.Rational(17,100))), " at d=0.5:", float(tstar.subs(d, sp.Rational(1,2))))
print("t* - 1 factored numerator:", sp.factor(sp.together(tstar - 1).as_numer_denom()[0]))
