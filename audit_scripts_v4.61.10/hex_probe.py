import numpy as np
from scipy.optimize import linprog, minimize
N=48
pts=[(i/N,j/N) for i in range(N+1) for j in range(N+1-i)]
P=np.array([p for p,q in pts]); Q=np.array([q for p,q in pts]); G=len(pts)
Aeq=np.zeros((4,2*G)); Aeq[0,:G]=1; Aeq[1,G:]=1; Aeq[2,:G]=P; Aeq[2,G:]=-P; Aeq[3,:G]=Q; Aeq[3,G:]=-Q
beq=np.array([1,1,0,0.])
def W(th):
    x,y,z=th; qv=x*P*P+(x+y-z)*P*Q+y*Q*Q
    r=linprog(np.concatenate([-qv,qv]),A_eq=Aeq,b_eq=beq,bounds=(0,None),method='highs'); return -r.fun
def Mhex(th):
    a,c,z=th; d=(a+c-z)/2
    v=[abs(a),abs(c),abs(z)]
    if c!=0:
        t=-d/c
        if -1<t<0: v.append(abs(a+2*d*t+c*t*t))
    if a!=0:
        t=d/a
        if 0<t<1: v.append(abs(a*t*t-2*d*t+c))
    if z!=0:
        t=(c-d)/z
        if 0<t<1: v.append(abs(z*t*t+2*(d-c)*t+c))
    return max(v)
# brute-force check of Mhex vs dense sampling of hexagon
rng=np.random.default_rng(3)
for _ in range(200):
    th=rng.uniform(-1,1,3); a,c,z=th; d=(a+c-z)/2
    best=0
    for u in np.linspace(-1,1,201):
        for v in np.linspace(-1,1,201):
            if abs(u+v)<=1: best=max(best,abs(a*u*u+2*d*u*v+c*v*v))
    assert abs(best-Mhex(th))<2e-4,(th,best,Mhex(th))
print("Mhex edge-candidate formula matches dense hexagon sampling on 200 random forms")
def R(th):
    th=np.array(th); m=Mhex(th)
    return 2*W(th/m)/1.0 if m>0 else 0
def Rneg(ang):
    th=np.array([np.cos(ang[0])*np.cos(ang[1]),np.sin(ang[0])*np.cos(ang[1]),np.sin(ang[1])])
    return -2*W(th/Mhex(th))
best=(0,None)
for s in range(14):
    a0=rng.uniform(0,2*np.pi,2)
    r=minimize(Rneg,a0,method='Nelder-Mead',options={'xatol':1e-3,'fatol':1e-6,'maxiter':120})
    if -r.fun>best[0]: best=(-r.fun,r.x)
ang=best[1]; th=np.array([np.cos(ang[0])*np.cos(ang[1]),np.sin(ang[0])*np.cos(ang[1]),np.sin(ang[1])]); th/=Mhex(th)
print("best R_hex found (grid lower bound):",best[0]," at (a,c,z)=",th," 12-8sqrt2=",12-8*2**.5, " 25/32=",25/32)
for name,th in [("p^2-q^2 (a=1,c=-1,z=1)",(1,-1,1)),("H*=(-1,1,1)",(-1,1,1)),("purity (1,1,1)",(1,1,1))]:
    th=np.array(th,float); print(name,"Mhex=",Mhex(th),"R_hex=",2*W(th/Mhex(th)))
