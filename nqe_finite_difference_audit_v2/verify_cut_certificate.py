#!/usr/bin/env python3
"""Independent exact-rational verification of the reported best cut certificate."""
from fractions import Fraction as F
points = [(F(0), F(1,2)), (F(3,8), F(0)), (F(3,8), F(5,8)), (F(1), F(0))]
weights = [5, -4, -4, 3]
alpha, beta, gamma = -1, 1, 1
Q = [alpha*p*p + beta*p*q + gamma*q*q for p,q in points]
assert sum(weights) == 0
assert sum(w*p for w,(p,q) in zip(weights,points)) == 0
assert sum(w*q for w,(p,q) in zip(weights,points)) == 0
weighted_Q = sum(w*x for w,x in zip(weights,Q))
sum_abs = sum(abs(w) for w in weights)
cut = 2*abs(weighted_Q)/sum_abs
assert Q == [F(1,4), F(-9,64), F(31,64), F(-1)]
assert weighted_Q == F(-25,8)
assert sum_abs == 16
assert cut == F(25,64)
print({"status":"PASS", "points":[[str(p),str(q)] for p,q in points], "weights":weights,
       "sum_w":sum(weights), "sum_wp":str(sum(w*p for w,(p,q) in zip(weights,points))),
       "sum_wq":str(sum(w*q for w,(p,q) in zip(weights,points))), "Q_values":[str(x) for x in Q],
       "weighted_Q":str(weighted_Q), "sum_abs_weights":sum_abs, "cut":str(cut)})
