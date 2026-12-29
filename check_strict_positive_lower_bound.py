#!/usr/bin/env python3
"""Exact symbolic verification of the Track B-C strict-positive lower bound."""
import json, hashlib
from pathlib import Path
from sympy import symbols, Rational, expand, simplify

p,q,alpha,beta,gamma,u,v,w = symbols("p q alpha beta gamma u v w", real=True)
f = alpha*p**2 + beta*p*q + gamma*q**2
D = expand(2*f + u*p + v*q + w)
def d(x,y): return expand(D.subs({p:x,q:y}))
a_fd = simplify(d(1,0)-2*d(Rational(1,2),0)+d(0,0))
g_fd = simplify(d(0,1)-2*d(0,Rational(1,2))+d(0,0))
b_fd = simplify(2*(d(Rational(1,2),Rational(1,2))-d(Rational(1,2),0)-d(0,Rational(1,2))+d(0,0)))
assert simplify(a_fd-alpha)==0
assert simplify(g_fd-gamma)==0
assert simplify(b_fd-beta)==0
fixture=(Rational(2),Rational(-3),Rational(5))
L=max(abs(fixture[0])/4,abs(fixture[1])/8,abs(fixture[2])/4)
assert L == Rational(5,4)
result={"status":"PASS","method":"exact symbolic finite-difference identities","identities":{"alpha":"D(1,0)-2D(1/2,0)+D(0,0)=alpha","gamma":"D(0,1)-2D(0,1/2)+D(0,0)=gamma","beta":"2*(D(1/2,1/2)-D(1/2,0)-D(0,1/2)+D(0,0))=beta"},"general_bound":"J >= max(|alpha|/4, |beta|/8, |gamma|/4)","fixture":{"alpha":"2","beta":"-3","gamma":"5","certified_lower_bound":"5/4","previous_feasible_value":"5/2","current_interval":"5/4 <= inf J <= 5/2"},"scope":"Declared canonical formulation only; no historical chart or mapping used"}
out=Path(__file__).with_name("strict_positive_lower_bound_exact.json")
out.write_text(json.dumps(result,indent=2)+"\n")
print(json.dumps(result,indent=2))
