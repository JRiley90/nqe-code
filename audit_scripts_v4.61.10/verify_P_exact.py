from fractions import Fraction as F
import itertools
f=lambda p,q:-p*p-p*q+q*q
Lp=lambda p,q:-p+F(3,4)*q+F(1,4)
def quad(G,v): return sum(G[i][j]*v[i]*v[j] for i in range(3) for j in range(3))
def outer(u): return [[u[i]*u[j] for j in range(3)] for i in range(3)]
h,fv=F(1,2),F(5,4)
S0=outer([h,-1,-h])                      # [1,p,q]
S1=[[0,0,0],[0,0,0],[0,0,fv]]            # p-block
S2=[[fv*a*b for b in (1,0,-1)] for a in (1,0,-1)]  # q-block
S3=[[0,0,0],[0,0,0],[0,0,fv]]            # r-block
def minors_psd(G):
    # all principal minors >=0
    import itertools
    for k in (1,2,3):
        for idx in itertools.combinations(range(3),k):
            M=[[G[i][j] for j in idx] for i in idx]
            d=M[0][0] if k==1 else (M[0][0]*M[1][1]-M[0][1]*M[1][0] if k==2 else
              M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])-M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])+M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]))
            if d<0: return False
    return True
print("all PSD (principal minors):",all(minors_psd(G) for G in (S0,S1,S2,S3)))
bad=0
for i in range(-20,21):
    for j in range(-20,21):
        p,q=F(i,7),F(j,7); v=[1,p,q]; r=1-p-q
        rhs=quad(S0,v)+p*quad(S1,v)+q*quad(S2,v)+r*quad(S3,v)
        if rhs!=Lp(p,q)-f(p,q): bad+=1
print("identity violations on 41x41 rational grid (deg<=3 poly, 41 pts/axis => exact):",bad)
