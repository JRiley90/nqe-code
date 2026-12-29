"""Independent audit of the cube-normalized theorem. Exact checks use fractions.Fraction.
Domain: triangle T = {p,q>=0, p+q<=1}. Q_theta(p,q) = x p^2 + (x+y-z) pq + y q^2.
"""
import itertools, sys
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog

def Qf(x, y, z):
    return lambda p, q: x*p*p + (x+y-z)*p*q + y*q*q

# --- claimed (corrected, Batch 23) envelopes: (U, L) as exact functions on the open/closed triangle
def env(v):
    x, y, z = v
    s = lambda p, q: p+q
    table = {
     (1,1,1):   (lambda p,q: p+q,                                lambda p,q: p*p+p*q+q*q),
     (-1,-1,-1):(lambda p,q: -(p*p+p*q+q*q),                     lambda p,q: -(p+q)),
     (1,1,-1):  (lambda p,q: (p+q)+(p*q/(p+q) if p+q else F(0)), lambda p,q: (p+q)**2),
     (-1,-1,1): (lambda p,q: -(p+q)**2,                          lambda p,q: -(p+q)-(p*q/(p+q) if p+q else F(0))),
     (1,-1,1):  (lambda p,q: p-(q*q/(1-p) if p!=1 else F(0)),    lambda p,q: p*p-q),
     (-1,1,-1): (lambda p,q: -p*p+q,                             lambda p,q: -p+(q*q/(1-p) if p!=1 else F(0))),
     (-1,1,1):  (lambda p,q: q-(p*p/(1-q) if q!=1 else F(0)),    lambda p,q: q*q-p),
     (1,-1,-1): (lambda p,q: p-q*q,                              lambda p,q: (p*p/(1-q) if q!=1 else F(0))-q),
    }
    return table[v]

def tri_grid(n):
    for i in range(n+1):
        for j in range(n+1-i):
            yield F(i, n), F(j, n)

def exact_checks():
    print("== Exact (Fraction) checks on triangle grid n=24 (includes boundary) ==")
    ok_all = True
    for v in itertools.product([1,-1], repeat=3):
        Q = Qf(*v); U, L = env(v)
        maj = mino = True; wmax = F(-1); arg = None
        for p, q in tri_grid(24):
            u, l, qq = U(p,q), L(p,q), Q(p,q)
            if u < qq: maj = False
            if l > qq: mino = False
            w = u - l
            if w > wmax: wmax, arg = w, (p,q)
        print(f"{v}: U>=Q {maj}  L<=Q {mino}  max W on grid n=24 = {wmax} ({float(wmax):.6f}) at {arg}")
        ok_all &= maj and mino
    return ok_all

def poly_identity_checks():
    print("== Identity checks (rational points) ==")
    bad = 0
    for p, q in tri_grid(12):
        s = p+q
        if s == 0: continue
        Q3 = p*p+3*p*q+q*q; U3 = s+p*q/s
        # corrected Vertex-3 identities
        if U3 - Q3 != (1-s)*(s+p*q/s): bad += 1
        if Q3 - s*s != p*q: bad += 1
        # Batch 24 claimed identity: U3-Q3 == (p^2 q + p q^2)/(p+q)  (== pq)
        b24 = (p*p*q+p*q*q)/s
        if U3 - Q3 == b24 and p*q != (1-s)*(s+p*q/s): pass
    print("Vertex 3 corrected identities violations:", bad)
    p, q = F(1,4), F(1,4); s = p+q
    U3 = s+p*q/s; Q3 = p*p+3*p*q+q*q
    print("Batch 24 claim U3-Q3 = (p^2q+pq^2)/(p+q)=pq =", (p*p*q+p*q*q)/s, " but actual U3-Q3 at (1/4,1/4) =", U3-Q3)
    # Batch 25: point mass at barycenter attains L3?  E Q = Q3(mu,nu) vs s^2
    mu, nu = F(1,4), F(1,4)
    print("Point mass at (1/4,1/4): Q3 =", mu*mu+3*mu*nu+nu*nu, " vs L3 = s^2 =", (mu+nu)**2, "-> point mass does NOT attain L3")

def measures_checks():
    print("== Attainment constructions (exact) ==")
    # vertex 3
    for mu, nu in [(F(1,4),F(1,4)),(F(1,8),F(1,2)),(F(3,8),F(1,16)),(F(1,5),F(1,7))]:
        s = mu+nu
        Q3 = lambda p,q: p*p+3*p*q+q*q
        # pi_L
        atoms = [((s,F(0)), mu/s), ((F(0),s), nu/s)]
        bar = (sum(w*a[0] for a,w in atoms), sum(w*a[1] for a,w in atoms))
        EL = sum(w*Q3(*a) for a,w in atoms)
        assert bar == (mu,nu) and EL == s*s and all(a[0]>=0 and a[1]>=0 and a[0]+a[1]<=1 for a,_ in atoms)
        # pi_U
        atoms = [((F(0),F(0)), 1-s), ((mu/s,nu/s), s)]
        bar = (sum(w*a[0] for a,w in atoms), sum(w*a[1] for a,w in atoms))
        EU = sum(w*Q3(*a) for a,w in atoms)
        assert bar == (mu,nu) and EU == s + mu*nu/s and all(a[0]>=0 and a[1]>=0 and a[0]+a[1]<=1 for a,_ in atoms)
    print("Vertex 3: pi_L and pi_U verified exactly on 4 test barycenters")
    # vertex 1 upper: three vertices
    for mu, nu in [(F(1,4),F(1,4)),(F(1,8),F(1,2))]:
        Q1 = lambda p,q: p*p+p*q+q*q
        atoms=[((F(1),F(0)),mu),((F(0),F(1)),nu),((F(0),F(0)),1-mu-nu)]
        assert sum(w*Q1(*a) for a,w in atoms) == mu+nu
    print("Vertex 1: U=p+q attained by 3-vertex mixture")
    # vertex 5 lower: points (mu,0),(mu,1-mu); upper: (1,0) + (0, nu/(1-mu))
    Q5 = lambda p,q: p*p-p*q-q*q
    for mu, nu in [(F(1,4),F(1,4)),(F(3,8),F(5,16)),(F(1,8),F(1,2))]:
        lam = nu/(1-mu)
        atoms=[((mu,F(0)),1-lam),((mu,1-mu),lam)]
        bar=(sum(w*a[0] for a,w in atoms),sum(w*a[1] for a,w in atoms))
        assert bar==(mu,nu) and sum(w*Q5(*a) for a,w in atoms)==mu*mu-nu
        atoms=[((F(1),F(0)),mu),((F(0),nu/(1-mu)),1-mu)]
        bar=(sum(w*a[0] for a,w in atoms),sum(w*a[1] for a,w in atoms))
        assert bar==(mu,nu) and sum(w*Q5(*a) for a,w in atoms)==mu-nu*nu/(1-mu)
    print("Vertex 5: lower (vertical-segment) and upper (vertex+left-edge) constructions verified")
    # vertex 5 Batch-21-style construction (vertex (0,1) + edge point) does NOT attain L5:
    mu,nu=F(1,4),F(1,4)
    atoms=[((F(0),F(1)),nu),((mu/(1-nu),F(0)),1-nu)]
    print("Vertex 5 L via (0,1)+(mu/(1-nu),0) gives", sum(w*Q5(*a) for a,w in atoms), "but L5 =", mu*mu-nu)
    # vertex 8: lower via (0,1)+(mu/(1-nu),0); upper via (0,nu),(1-nu,nu)
    Q8 = lambda p,q: p*p+p*q-q*q
    for mu, nu in [(F(1,4),F(1,4)),(F(5,16),F(3,8)),(F(1,8),F(1,2))]:
        atoms=[((F(0),F(1)),nu),((mu/(1-nu),F(0)),1-nu)]
        bar=(sum(w*a[0] for a,w in atoms),sum(w*a[1] for a,w in atoms))
        assert bar==(mu,nu) and sum(w*Q8(*a) for a,w in atoms)==mu*mu/(1-nu)-nu
        a0=(F(0),nu); a1=(1-nu,nu); w1=mu/(1-nu)
        atoms=[(a0,1-w1),(a1,w1)]
        bar=(sum(w*a[0] for a,w in atoms),sum(w*a[1] for a,w in atoms))
        assert bar==(mu,nu) and sum(w*Q8(*a) for a,w in atoms)==mu-nu*nu
    print("Vertex 8: lower (vertex (0,1)+edge pt) and upper (two pts on q=nu) verified")

def lp_width(theta, N=64):
    """W(theta)= max over pairs of measures P,R on a grid with equal barycentre of E_P Q - E_R Q."""
    x,y,z = theta
    pts=[(i/N,j/N) for i in range(N+1) for j in range(N+1-i)]
    qv=np.array([x*p*p+(x+y-z)*p*q+y*q*q for p,q in pts])
    G=len(pts)
    P=np.array([p for p,q in pts]); Qq=np.array([q for p,q in pts])
    c=np.concatenate([-qv, qv])  # maximise
    Aeq=np.zeros((4,2*G)); beq=np.zeros(4)
    Aeq[0,:G]=1; beq[0]=1
    Aeq[1,G:]=1; beq[1]=1
    Aeq[2,:G]=P; Aeq[2,G:]=-P
    Aeq[3,:G]=Qq; Aeq[3,G:]=-Qq
    r=linprog(c,A_eq=Aeq,b_eq=beq,bounds=(0,None),method='highs')
    return -r.fun

def lp_checks():
    print("== LP check of W(theta) (grid N=64, lower bound on true W; exact when optimizers are on grid) ==")
    for v in itertools.product([1,-1],repeat=3):
        print(v, round(lp_width(v),6))
    print("25/64 =",25/64," 1/3 =",1/3)
    rng=np.random.default_rng(0)
    mx=0; worst=None
    for _ in range(300):
        t=rng.uniform(-1,1,3)
        w=lp_width(tuple(t),N=40)
        if w>mx: mx,worst=w,t
    print("max W over 300 random cube points (N=40):",mx,"at",worst)
    # edges / faces: is the max attained only at vertices?  probe edge midpoints and a flat edge scan
    print("Edge probes (vertex3 (1,1,-1) -> vertex5 (1,-1,1)):")
    for t in [0,0.25,0.5,0.75,1]:
        th=(1,1-2*t,-1+2*t); print(" t=",t,th,round(lp_width(th),6))
    print("Edge probes (vertex3 (1,1,-1) -> vertex1 (1,1,1)):")
    for t in [0,0.25,0.5,0.75,1]:
        th=(1,1,-1+2*t); print(" t=",t,th,round(lp_width(th),6))
    print("Edge probes (vertex3 (1,1,-1) -> vertex8 (1,-1,-1)):")
    for t in [0,0.25,0.5,0.75,1]:
        th=(1,1-2*t,-1); print(" t=",t,th,round(lp_width(th),6))

def lipschitz_probe():
    print("== Lipschitz probe ==")
    rng=np.random.default_rng(1)
    best_l2=0;best_l1=0;best_inf=0
    for _ in range(300):
        a=rng.uniform(-1,1,3); b=rng.uniform(-1,1,3)
        d=abs(lp_width(tuple(a),32)-lp_width(tuple(b),32))
        dd=a-b
        best_l2=max(best_l2,d/np.linalg.norm(dd)); best_l1=max(best_l1,d/np.abs(dd).sum()); best_inf=max(best_inf,d/np.abs(dd).max())
    print("empirical max |dW|/||d||_2 =",best_l2," /||d||_1 =",best_l1," /||d||_inf =",best_inf)

if __name__=="__main__":
    exact_checks(); poly_identity_checks(); measures_checks(); lp_checks(); lipschitz_probe()
