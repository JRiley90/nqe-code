"""Ansatz: T = (s0+s1 p+s2 q)^2 + p(a0+l)^2 + q(b0+l)^2 + r(c0+l)^2,  l=alpha p+beta q, r=1-p-q.
The three localizer squares share the same linear part l, so all cubic terms cancel identically.
Expanded: T = sigma0 + a0^2 p + b0^2 q + c0^2 r + 2 l (c0 + (a0-c0)p + (b0-c0)q) + l^2."""
import numpy as np
from scipy.optimize import least_squares
rng=np.random.default_rng(1)
f=lambda p,q:-p*p-p*q+q*q
Lp=lambda p,q:-p+0.75*q+0.25; Lm=lambda p,q:-p+0.75*q-9/64
tg={"P":lambda p,q:Lp(p,q)-f(p,q),"Q":lambda p,q:f(p,q)-Lm(p,q)}
pts=rng.uniform(-1,1.5,(40,2)); p=pts[:,0]; q=pts[:,1]; r=1-p-q
def model(x):
    s0,s1,s2,a0,b0,c0,al,be=x; l=al*p+be*q
    return (s0+s1*p+s2*q)**2+p*(a0+l)**2+q*(b0+l)**2+r*(c0+l)**2
for k,tf in tg.items():
    sols=[]
    for t in range(400):
        r_=least_squares(lambda x:model(x)-tf(p,q),rng.normal(0,1,8),xtol=1e-15,ftol=1e-15,gtol=1e-15)
        if np.max(np.abs(r_.fun))<1e-11: sols.append(np.round(r_.x,6))
    print(k,"solutions found:",len(sols))
    seen=[]
    for s in sols:
        key=tuple(np.round(np.abs(s[:3]),3))+tuple(np.round(s[3:],3))
        if key not in seen: seen.append(key)
    for s in seen[:8]: print("  ",s)
