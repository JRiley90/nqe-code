"""Hex supremum: M_hex, M_cube, and W_max via LP over finite support on Delta2.
Delta2 = {(p,q)>=0, p+q<=1}. f_H(p,q)=a p^2+2d p q + c q^2.
W_max(H) = max_{P,Q equal barycentre} E_P f - E_Q f  (one LP over support grid).
"""
import numpy as np
from scipy.optimize import linprog

def grid_points(N):
    pts=[]
    for i in range(N+1):
        for j in range(N+1-i):
            pts.append((i/N, j/N))
    return np.array(pts, dtype=float)

def fvals(pts, a,d,c):
    p,q = pts[:,0], pts[:,1]
    return a*p*p + 2*d*p*q + c*q*q

def W_max_lp(a,d,c, N=24, return_detail=False):
    pts = grid_points(N)
    fv = fvals(pts,a,d,c)
    n=len(pts)
    # variables [P (n), Q (n)]; maximise sum (P-Q) f  => minimise -...
    cobj = np.concatenate([-fv, fv])
    Aeq = np.zeros((4, 2*n))
    Aeq[0,:n]=1.0; Aeq[1,n:]=1.0
    Aeq[2,:n]=pts[:,0]; Aeq[2,n:]=-pts[:,0]
    Aeq[3,:n]=pts[:,1]; Aeq[3,n:]=-pts[:,1]
    beq = np.array([1.,1.,0.,0.])
    res = linprog(cobj, A_eq=Aeq, b_eq=beq, bounds=(0,1), method='highs')
    if not res.success:
        raise RuntimeError(res.message)
    W = -res.fun
    if return_detail:
        P=res.x[:n]; Q=res.x[n:]
        m = P@pts
        return W, m, pts, P, Q
    return W

def M_cube(a,d,c):
    return max(abs(a), abs(c), abs(a-2*d+c))

def M_hex(a,d,c, detail=False):
    """Exact max of |f| over hexagon D-D, via 3 representative edges + endpoints.
    Edges (up to sign): E_A v=1,u in [-1,0]; E_B u=1,v in [-1,0]; E_C v=1-u,u in [0,1].
    """
    z = a-2*d+c
    D = a*c-d*d
    cand = [abs(a), abs(c), abs(z)]
    info = {'a':abs(a),'c':abs(c),'z':abs(z),'A_stat':None,'B_stat':None,'C_stat':None}
    # E_A: f(u,1)=a u^2+2d u + c, stat u*=-d/a
    if a!=0:
        u = -d/a
        if -1 < u < 0:
            v = abs(D/a); cand.append(v); info['A_stat']=(u,v)
    # E_B: f(1,v)=a+2d v + c v^2, stat v*=-d/c
    if c!=0:
        v = -d/c
        if -1 < v < 0:
            val = abs(D/c); cand.append(val); info['B_stat']=(v,val)
    # E_C: f(u,1-u)= z u^2+2(d-c)u + c, stat u*=(c-d)/z
    if z!=0:
        u = (c-d)/z
        if 0 < u < 1:
            val = abs(D/z); cand.append(val); info['C_stat']=(u,val)
    M = max(cand)
    if detail:
        return M, info
    return M

def R_hex(a,d,c,N=24):
    M=M_hex(a,d,c)
    if M==0: return 0.0
    return 2*W_max_lp(a,d,c,N=N)/M

if __name__=="__main__":
    import time
    cases = {
      'H* (-1,-.5,1)': (-1,-0.5,1),
      'H_base (1,0,-1)': (1,0,-1),
      'H_II (1,.5,1)': (1,0.5,1),
      'V (1,1,0)': (1,1,0),
      'CaseI (1,1.5,1)': (1,1.5,1),
      'gamma .75 (1,.5,-.75)': (1,0.5,-0.75),
      'gamma 1 (1,.5,-1)': (1,0.5,-1),
      'gamma .1 (1,.5,-.1)': (1,0.5,-0.1),
      'gamma .25 (1,.5,-.25)': (1,0.5,-0.25),
    }
    for name,(a,d,c) in cases.items():
        t0=time.time()
        for N in (16,24):
            W=W_max_lp(a,d,c,N=N)
            print(f"{name} N={N} W={W:.8f} Mhex={M_hex(a,d,c):.6f} Mcube={M_cube(a,d,c):.6f} Rhex={2*W/M_hex(a,d,c):.8f} Rcube={2*W/M_cube(a,d,c):.8f} ({time.time()-t0:.1f}s)")
