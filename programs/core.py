"""Two quadratic forms on the two-dimensional solution space of X'' = P X (' = D d/dr, D a quartic with four real roots, P a polynomial),
and their difference between two neighbouring roots.
  D(r) = -L(r-r1)(r-r2)(r-r3)(r+r1+r2+r3),  L, A chosen so that D(r) = (1-L r^2)(r^2+A^2) - 2Mr,
  P(r) = (E + mu2 r^2) D(r) - X^2 (w(r^2+A^2) - A m)^2,  X = 1 + L A^2,  E = l-th eigenvalue of an angular operator depending on m, w.
u_j^(+-) are the solutions (r_j^2+A^2)^(-1/2) exp(+- i w_j r_*) at the root r_j, dr_* = X(r^2+A^2)dr/D, w_j = w - m A/(r_j^2+A^2).
Form U: built from the solutions at the second and third root.  Form C: built from the real solution that satisfies a boundary condition at a
wall r = r0 < r1 and is continued around r1 on both sides.  All radial series: python-flint, 400 bits, midpoints only (no error bounds).
Number of terms: near another singular point at distance d the solutions oscillate like |r - r_i|^(i nu), nu = w_i/(2 kappa_i), and the n-th term
of the series at distance q d is of size exp(pi nu/2) q^n/n.  So the series is continued until the terms are below 1e-60, not for a fixed number."""
import numpy as np
from flint import acb, arb, ctx
ctx.prec = 400; TOL = 1e-60; NMAX = 8000
num = lambda z: float(abs(z).mid())
NAMES = 'mpc'                                   # first, second, third positive root
class Quartic:
    def __init__(h, r1, r2, r3, mu2_over_3L):
        rm, rp, rc = arb(r1), arb(r2), arb(r3); ro = -(rm+rp+rc); h.r = dict(m=rm, p=rp, c=rc); h.ro = ro
        s = rm**2+rp**2+rc**2+rm*rp+rm*rc+rp*rc; pr = rm*rp*rc*(rm+rp+rc)
        y = (s+(s*s+4*pr).sqrt())/2; h.lam = 1/y; h.a2 = pr/y; h.a = h.a2.sqrt(); h.Xi = 1+h.lam*h.a2; h.mu2 = 3*h.lam*arb(mu2_over_3L)
        h.A = {j: h.r[j]**2+h.a2 for j in NAMES}; h.Om = {j: h.a/h.A[j] for j in NAMES}; h.q = {}
        for j in NAMES:                         # D = x q(x), x = r - r_j
            b = [h.r[j]-t for i, t in enumerate((rm, rp, rc, ro)) if i != NAMES.index(j)]
            h.q[j] = [-h.lam*c for c in (b[0]*b[1]*b[2], b[0]*b[1]+b[0]*b[2]+b[1]*b[2], b[0]+b[1]+b[2], arb(1))]
        h.kap = {j: abs(h.q[j][0])/(2*h.Xi*h.A[j]) for j in NAMES}
        gap = min(float(rp-rm), float(rc-rp)); h.r_in = (rm+rp)/2; h.r_out = rp+arb(.6*gap)
        h.f = {j: float(h.Om[j]) for j in NAMES}
def matrix(h, m, w, n=48):
    """angular operator in the normalised associated Legendre functions; J = multiplication by x = cos"""
    M = abs(m); N = n+12; L = np.arange(M, M+N); b = np.sqrt((L[1:]**2-M*M)/(4.*L[1:]**2-1)); J = np.diag(b, 1)+np.diag(b, -1)
    I = np.eye(N); e = float(h.lam*h.a2); a = float(h.a); X = 1+e; J2 = J@J; g = I+e*J2; gi = np.linalg.inv(g); Lm = np.diag(L*(L+1.))
    T = (g@Lm+Lm@g)/2+e*(I-3*J2)+m*m*e*(X*gi+I)-2*X*X*m*a*w*gi+X*X*a*a*w*w*(gi@(I-J2))+float(h.mu2)*a*a*J2
    return ((T+T.T)/2)[:n, :n]
def legendre(m, n, x):
    """values at x of the normalised (int_-1^1 = 1) associated Legendre functions of degree |m|, ..., |m|+n-1"""
    M = abs(m); p = np.sqrt(.5)
    for k in range(1, M+1): p *= np.sqrt((2*k+1)/(2.*k)*(1-x*x))
    out = [p]; prev = 0.
    for L in range(M+1, M+n):
        A = np.sqrt((4.*L*L-1)/(L*L-M*M)); B = np.sqrt(((L-1.)**2-M*M)/(4*(L-1.)**2-1)); out.append(A*(x*out[-1]-B*prev)); prev = out[-2]
    return np.array(out)
def angular(h, l, m, w, xs=()):
    """eigenvalue and squared eigenfunction at the points xs"""
    E, V = np.linalg.eigh(matrix(h, m, w)); k = l-abs(m); v = V[:, k]
    return E[k], [float(v@legendre(m, len(v), x))**2 for x in xs]
def series(h, j, wj, E, w, m, xmax):
    """r -> (u_j^+, D d/dr u_j^+), |r - r_j| <= xmax: power series times |x|^rho, rho = i w_j X (r_j^2+A^2)/D'(r_j); stops after 12 consecutive terms below TOL"""
    q = h.q[j]; r = h.r[j]; Xi = h.Xi
    K = [w*(r*r+h.a2)-h.a*m, 2*r*w, w]; KK = [K[0]*K[0], 2*K[0]*K[1], K[1]*K[1]+2*K[0]*K[2], 2*K[1]*K[2], K[2]*K[2]]
    P = [arb(0)]*8
    for i, c in enumerate([E+h.mu2*r*r, 2*h.mu2*r, h.mu2]):
        for k, d in enumerate(q): P[i+k+1] = P[i+k+1]+c*d
    for i, c in enumerate(KK): P[i] = P[i]-Xi*Xi*c
    rho = acb(0, 1)*wj*Xi*h.A[j]/q[0]; c = [acb(1)]; Y = [q[0]*rho]; pw = arb(1); small = n = 0
    while small < 12:
        n += 1; pw = (pw*xmax).mid()
        if n > NMAX: raise ArithmeticError('series does not converge')
        G = sum((q[i]*(rho+n-i)*c[n-i] for i in range(1, min(3, n)+1)), acb(0))
        H = sum((q[i]*(rho+n-i)*Y[n-i] for i in range(1, min(3, n)+1)), acb(0))
        B = sum((P[i]*c[n-i] for i in range(1, min(7, n)+1)), acb(0))
        t = q[0]*(rho+n); cn = ((B-H-t*G)/(t*t-P[0])).mid(); c.append(cn); Y.append((t*cn+G).mid())
        small = small+1 if num(cn*pw)+num(Y[-1]*pw) < TOL else 0
    nt = len(c)
    def u(rr):
        x = rr-r; X = acb(0); Z = acb(0)
        for n in range(nt-1, -1, -1): X = (X*x+c[n]).mid(); Z = (Z*x+Y[n]).mid()
        f = (rho*abs(x).log()).exp()/h.A[j].sqrt(); return (X*f).mid(), (Z*f).mid()
    u.terms = nt; return u
bar = lambda v: tuple(z.conjugate() for z in v)
wr = lambda f, g: f[0]*g[1]-f[1]*g[0]
class Mode:
    def __init__(o, h, l, m, w1, wall, xs=(), phase=0., tfac=1., swap=False):
        """w1 = w - m Omega_1.  phase, tfac, swap: deliberately wrong variants (controls)"""
        o.h = h; w1 = arb(w1); w = w1+m*h.Om['m']; o.w1 = w1; w2 = w-m*h.Om['p']; w3 = w-m*h.Om['c']
        E, o.S2 = angular(h, l, m, float(w), xs); E = arb(float(E)); I2 = acb(0, 2)*h.Xi; pi = arb.pi()
        x = pi*w1/h.kap['m']; y = pi*w2/h.kap['p']; z = pi*w3/h.kap['c']
        x1 = max(h.r_in-h.r['m'], h.r['m']-wall, arb('.1')); x2 = max(h.r['p']-h.r_in, h.r_out-h.r['p'])
        u1 = series(h, 'm', w1, E, w, m, x1); u2 = series(h, 'p', w2, E, w, m, x2); u3 = series(h, 'c', w3, E, w, m, h.r['c']-h.r_out); o.u1 = u1; o.terms = max(u1.terms, u2.terms, u3.terms)
        P = u2(h.r_in); Q = u1(h.r_in); pm = bar(P); T2 = wr(pm, Q)/wr(bar(Q), Q); R2 = wr(pm, bar(Q))/wr(Q, bar(Q))      # u_2^- = T2 u_1^- + R2 u_1^+
        P = u2(h.r_out); C = u3(h.r_out); a = wr(bar(P), C)/I2; R = -wr(P, C)/wr(bar(P), C); a2 = (a*a.conjugate()).real; tau = w2*w3/a2; o.tau = float(tau)
        o.err = max(num((T2*T2.conjugate()-R2*R2.conjugate()).real*w1/w2-1), num(1-(R*R.conjugate()).real-tau)/(1+abs(o.tau)))
        G = [[acb(0)]*2 for _ in range(2)]                                                                               # index 0: u_1^-, 1: u_1^+
        def add(cf, v):
            for i in range(2):
                for k in range(2): G[i][k] = (G[i][k]+cf*v[i]*v[k].conjugate()).mid()
        ey = (y/2).exp()
        for s in (ey, 1/ey): add(1/(2*w2*y.sinh()), (R2.conjugate()/s+s*R*T2, T2.conjugate()/s+s*R*R2))
        add((w3 if not swap else abs(w3))*z.coth()/a2, (T2, R2)); o.U = [r[:] for r in G]
        B = u1(wall); xx = x*arb(tfac); ex = (xx/2).exp(); o.G = []
        for k in (0, 1):                                                                                                 # wall: X = 0, or D X' = 0
            ph = -B[k].conjugate()/B[k]*acb(0, phase).exp(); G = [r[:] for r in o.U]
            for s in (ex, 1/ex): add(-1/(2*w1*xx.sinh()), (acb(s), ph/s))
            o.G.append(G)
        o.e = float((w1*w1*o.G[0][0][0]).real)
    def at(o, eps):
        """at r = r1 + eps: the components v, u = ((-i w1 +- d/dr_*)/2) X and X/(1+|r_*|) of (u_1^-, u_1^+)"""
        h = o.h; r = h.r['m']+arb(eps); X, Y = o.u1(r); d = Y/(h.Xi*(r*r+h.a2)); i = acb(0, 1)*o.w1; lg = 1+abs(arb(eps).log())/(2*h.kap['m'])
        Xc, dc = X.conjugate(), d.conjugate()
        return dict(v=((dc-i*Xc)/2, (d-i*X)/2), u=((-dc-i*Xc)/2, (-d-i*X)/2), o=(Xc/lg, X/lg))
def form(G, p, q): return sum((G[i][k]*p[i]*q[k].conjugate() for i in range(2) for k in range(2)), acb(0))
def wall_ok(h, wall, n=60):
    """D (1 - A Om sin^2)^2 > (1+L A^2 cos^2) sin^2 Om^2 (r^2-r1^2)^2 between the wall and r1 (needed for a one-sided energy)"""
    a, lam, rm, Om = float(h.a), float(h.lam), float(h.r['m']), h.f['m']
    r = np.linspace(float(wall), rm-1e-6, n)[:, None]; s2 = np.sin(np.linspace(0, np.pi/2, 40))[None, :]**2
    D = -lam*(r-rm)*(r-float(h.r['p']))*(r-float(h.r['c']))*(r-float(h.ro))
    return bool(np.all(D*(1-a*Om*s2)**2 > (1+lam*a*a*(1-s2))*s2*Om**2*(r*r-rm*rm)**2))
