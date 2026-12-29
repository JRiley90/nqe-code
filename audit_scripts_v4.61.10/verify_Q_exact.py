from fractions import Fraction as F
f=lambda p,q:-p*p-p*q+q*q
Lm=lambda p,q:-p+F(3,4)*q-F(9,64)
T=lambda p,q:f(p,q)-Lm(p,q)
bad=0
for i in range(-20,21):
    for j in range(-20,21):
        p,q=F(i,7),F(j,7); r=1-p-q
        rhs=F(9,10)*(q-F(3,8))**2+p*F(9,10)*(F(29,24)-F(4,3)*p-q)**2+q*F(1,10)*(q-F(3,8))**2+r*F(1,10)*(-F(3,8)+4*p+q)**2
        bad+= rhs!=T(p,q)
print("Q identity violations:",bad)
