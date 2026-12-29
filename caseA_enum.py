"""EXACT enumeration for Case A of the scalar-gap proof (separable phi).
x = e1 (vertex). D_A(y,lam) = sum_i [phi(m_i) - (1-lam)*phi(y_i)],
m1 = lam+(1-lam)*y1, m2 = (1-lam)*y2, m3 = (1-lam)*y3, y in Delta2.
For fixed lam, D_A is PL in (y1,y2); cells cut by lines y1=tau, y1=(tau-lam)/(1-lam),
y2=tau, y2=tau/(1-lam), y1+y2=1-tau, y1+y2=1-tau/(1-lam) (tau in {1/6,1/3,2/3}),
plus boundaries. Cell vertices: V x H, V x Dg, H x Dg. Along each family D_A(lam)
is PL in lam (every y_i has denominator (1-lam) or is constant, so
(1-lam)*phi(y_i) is affine on each piece); kinks are where any argument
equals a tau in {0,1/6,1/3,2/3,1}. Evaluate D exactly (Fractions) at all
kink lam. Self-check: midpoint of each consecutive kink pair must lie
exactly on the chord (PL verification); any failure is reported.
"""
import sympy as sp
from fractions import Fraction as F

lam = sp.symbols('lam')
TAUS = [F(1,6), F(1,3), F(2,3)]
KNOTS = [F(0), F(1,6), F(1,3), F(2,3), F(1)]
VALS  = [F(0), F(4,9), F(5,9), F(4,9), F(0)]

def phi_frac(t):
    assert F(0) <= t <= F(1), t
    for j in range(4):
        if KNOTS[j] <= t <= KNOTS[j+1]:
            if t == KNOTS[j]: return VALS[j]
            return VALS[j] + (VALS[j+1]-VALS[j])*(t-KNOTS[j])/(KNOTS[j+1]-KNOTS[j])
    raise ValueError(t)

def D_frac(y1, y2, l):
    y3 = 1 - y1 - y2
    m1 = l + (1-l)*y1; m2 = (1-l)*y2; m3 = (1-l)*y3
    return (phi_frac(m1) - (1-l)*phi_frac(y1)
            + phi_frac(m2) - (1-l)*phi_frac(y2)
            + phi_frac(m3) - (1-l)*phi_frac(y3))

def to_frac(x):
    x = sp.Rational(x)
    return F(int(x.p), int(x.q))

def cand_lams(exprs):
    out = {F(0), F(1)}
    for e in exprs:
        for tau in [F(0), F(1,6), F(1,3), F(2,3), F(1)]:
            sol = sp.solve(sp.Eq(e, sp.Rational(tau.numerator, tau.denominator)), lam, dict=True)
            for s in sol:
                v = s[lam]
                if v.is_real and 0 <= v <= 1:
                    if v.is_rational:
                        out.add(to_frac(v))
                    else:
                        raise RuntimeError(f"non-rational kink lam {v} for {e} = {tau}")
    return sorted(out)

def eval_at(y1e, y2e, l):
    lr = sp.Rational(l.numerator, l.denominator)
    y1 = to_frac(sp.Rational(y1e.subs(lam, lr))); y2 = to_frac(sp.Rational(y2e.subs(lam, lr)))
    if not (F(0) <= y1 <= F(1) and F(0) <= y2 <= F(1) and y1+y2 <= F(1)):
        return None
    return (y1, y2, D_frac(y1, y2, l))

V = []
for c in [F(0), F(1), F(1,6), F(1,3), F(2,3)]:
    V.append((f"y1={c}", sp.Rational(c.numerator, c.denominator)))
for tau in TAUS:
    V.append((f"y1=({tau}-lam)/(1-lam)", (sp.Rational(tau.numerator, tau.denominator)-lam)/(1-lam)))
H = []
for c in [F(0), F(1), F(1,6), F(1,3), F(2,3)]:
    H.append((f"y2={c}", sp.Rational(c.numerator, c.denominator)))
for tau in TAUS:
    H.append((f"y2={tau}/(1-lam)", sp.Rational(tau.numerator, tau.denominator)/(1-lam)))
DG = []
for c in [F(0), F(1)]:
    DG.append((f"y1+y2={c}", sp.Rational(c.numerator, c.denominator)))
for tau in TAUS:
    DG.append((f"y1+y2=1-{tau}", 1-sp.Rational(tau.numerator, tau.denominator)))
    DG.append((f"y1+y2=1-{tau}/(1-lam)", 1-sp.Rational(tau.numerator, tau.denominator)/(1-lam)))

best = (F(-1), None); nfam = 0; pl_fail = 0; pl_checked = 0
def check_family(name, y1e, y2e):
    global best, nfam, pl_fail, pl_checked
    nfam += 1
    y3e = 1 - y1e - y2e
    m1e = lam + (1-lam)*y1e; m2e = (1-lam)*y2e; m3e = (1-lam)*y3e
    args = [y1e, y2e, y3e, m1e, m2e, m3e]
    cands = cand_lams(args)
    vals = {}
    for l in cands:
        try:
            r = eval_at(y1e, y2e, l)
        except Exception:
            r = None
        if r is not None:
            vals[l] = r[2]
            if r[2] > best[0]:
                best = (r[2], (name, r[0], r[1], l))
    # PL self-check on consecutive candidate pairs
    ls = sorted(vals)
    for a, b in zip(ls, ls[1:]):
        mid = (a+b)/2
        try:
            r = eval_at(y1e, y2e, mid)
        except Exception:
            r = None
        if r is None:
            continue
        pl_checked += 1
        chord = vals[a] + (vals[b]-vals[a])*(mid-a)/(b-a)
        if r[2] != chord:
            pl_fail += 1
            print(f"  PL-FAIL family {name} interval [{a},{b}]: D(mid)={r[2]} chord={chord}")

for vn, ve in V:
    for hn, he in H:
        check_family(f"VxH {vn} & {hn}", ve, he)
for vn, ve in V:
    for dn, de in DG:
        check_family(f"VxDg {vn} & {dn}", ve, de-ve)
for hn, he in H:
    for dn, de in DG:
        check_family(f"HxDg {hn} & {dn}", de-he, he)

print(f"families checked: {nfam}; PL intervals checked: {pl_checked}, failures: {pl_fail}")
print(f"Case A exact max D = {best[0]} = {float(best[0]):.9f}")
print(f"attained at family {best[1][0]}, y1={best[1][1]}, y2={best[1][2]}, lam={best[1][3]}")
