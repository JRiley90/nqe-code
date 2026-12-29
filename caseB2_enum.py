"""Re-run of enum_b2 with PL self-check: for each family, D(lam) at the
midpoint of each consecutive kink pair must lie exactly on the chord.
Also cross-checks the B2 max against a dense vectorised random search."""
import subprocess, sys
sys.path.insert(0, '.')
# import the pieces from enum_b2 by exec'ing it with the check added:
# simpler: copy the family construction here (same as enum_b2.py) with check.
import sympy as sp
from fractions import Fraction as F
import numpy as np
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
def D_frac(a,b,l):
    m2 = l*(1-a) + (1-l)*b
    return (phi_frac(l*a) - l*phi_frac(a) + phi_frac(m2) - l*phi_frac(1-a) - (1-l)*phi_frac(b)
            + phi_frac((1-l)*(1-b)) - (1-l)*phi_frac(1-b))
def to_frac(x):
    x = sp.Rational(x); return F(int(x.p), int(x.q))
def cand_lams(exprs):
    out = {F(0), F(1)}
    for e in exprs:
        for tau in [F(0), F(1,6), F(1,3), F(2,3), F(1)]:
            for s in sp.solve(sp.Eq(e, sp.Rational(tau.numerator, tau.denominator)), lam, dict=True):
                v = s[lam]
                if v.is_real and 0 <= v <= 1:
                    if v.is_rational: out.add(to_frac(v))
                    else: raise RuntimeError(f"non-rational kink {v}")
    return sorted(out)
def eval_at(ae, be, l):
    lr = sp.Rational(l.numerator, l.denominator)
    a = to_frac(sp.Rational(ae.subs(lam, lr))); b = to_frac(sp.Rational(be.subs(lam, lr)))
    if not (F(0) <= a <= F(1) and F(0) <= b <= F(1)): return None
    return (a, b, D_frac(a, b, l))
V = [(f"a={c}", sp.Rational(c.numerator, c.denominator)) for c in [F(0),F(1),F(1,6),F(1,3),F(2,3),F(5,6)]]
V += [(f"a={tau}/lam", sp.Rational(tau.numerator, tau.denominator)/lam) for tau in TAUS]
H = [(f"b={c}", sp.Rational(c.numerator, c.denominator)) for c in [F(0),F(1),F(1,6),F(1,3),F(2,3),F(5,6)]]
H += [(f"b=1-{tau}/(1-lam)", 1-sp.Rational(tau.numerator, tau.denominator)/(1-lam)) for tau in TAUS]
best=(F(-1),None); nfam=0; pl_fail=0; pl_checked=0
def check_family(name, ae, be):
    global best, nfam, pl_fail, pl_checked
    nfam+=1
    m2 = lam*(1-ae)+(1-lam)*be
    args=[lam*ae, ae, m2, 1-ae, be, (1-lam)*(1-be), 1-be]
    cands=cand_lams(args); vals={}
    for l in cands:
        try: r=eval_at(ae,be,l)
        except Exception: r=None
        if r is not None:
            vals[l]=r[2]
            if r[2]>best[0]: best=(r[2],(name,r[0],r[1],l))
    ls=sorted(vals)
    for a,b in zip(ls,ls[1:]):
        mid=(a+b)/2
        try: r=eval_at(ae,be,mid)
        except Exception: r=None
        if r is None: continue
        pl_checked+=1
        chord=vals[a]+(vals[b]-vals[a])*(mid-a)/(b-a)
        if r[2]!=chord:
            pl_fail+=1; print(f"  PL-FAIL {name} [{a},{b}]: D(mid)={r[2]} chord={chord}")
for vn,ve in V:
    for hn,he in H: check_family(f"VxH {vn}&{hn}", ve, he)
for vn,ve in V:
    for tau in TAUS:
        t=sp.Rational(tau.numerator,tau.denominator)
        check_family(f"VxDg {vn}&m2={tau}", ve, (t-lam+lam*ve)/(1-lam))
for hn,he in H:
    for tau in TAUS:
        t=sp.Rational(tau.numerator,tau.denominator)
        check_family(f"HxDg {hn}&m2={tau}", ((1-lam)*he-(t-lam))/lam, he)
print(f"families: {nfam}; PL intervals checked: {pl_checked}, failures: {pl_fail}")
print(f"Case B2 exact max D = {best[0]} at {best[1]}")
# independent numeric cross-check of Case B2 max
knots=np.array([0,1/6,2/6,3/6,4/6,5/6,1.0]); vls=np.array([0,4/9,5/9,1/2,4/9,2/9,0.0])
def phi(t): return np.interp(t,knots,vls)
rng=np.random.default_rng(5)
mx=0
for _ in range(20):
    n=300000
    a=rng.random(n); b=rng.random(n); l=rng.random(n)
    m2=l*(1-a)+(1-l)*b
    d=(phi(l*a)-l*phi(a)+phi(m2)-l*phi(1-a)-(1-l)*phi(b)+phi((1-l)*(1-b))-(1-l)*phi(1-b))
    mx=max(mx,float(np.max(d)))
print(f"Case B2 random-search max (6M points): {mx:.6f}")
