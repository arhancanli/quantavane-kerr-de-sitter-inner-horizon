"""Double precision: angular eigenvalues E_lm(w) (Galerkin matrix in associated Legendre functions), radial solutions by power series, and
e_lm(w) from its definition (1) and from the identity (3) of the paper. No error bounds. Reliable only for small l and moderate w/kappa:
modes() stops with an error when its internal check (flux conservation) is worse than 1e-6."""
import numpy as np
from numpy.polynomial import polynomial as P
NT = 110

class Quartic:
    def __init__(s, M, a, Lam, mu2):
        s.a, s.lam, s.mu2 = a, Lam/3, mu2
        s.Xi = 1+s.lam*a*a
        s.D = np.array([a*a, -2*M, 1-s.lam*a*a, 0., -s.lam])       # ascending
        r = np.sort(P.polyroots(s.D).real)
        for _ in range(4): r = r-P.polyval(r, s.D)/P.polyval(r, P.polyder(s.D))
        s.ro, s.rm, s.rp, s.rc = r
        s.r = dict(m=s.rm, p=s.rp, c=s.rc)
        s.Om = {j: a/(x*x+a*a) for j, x in s.r.items()}
        s.ka = {j: abs(P.polyval(x, P.polyder(s.D)))/(2*s.Xi*(x*x+a*a)) for j, x in s.r.items()}
        s.sing = np.array([s.ro, s.rm, s.rp, s.rc])

def angular(h, m, w, lmax, n=None):
    """matrix method in associated Legendre functions: nodes, weights, basis"""
    m = abs(m)*1; k = (lmax-m+1)+40 if n is None else n                        # with 16 the relative error is 3.5e-9 at l = m = 330
    x, wt = np.polynomial.legendre.leggauss(m+k+30)
    s2 = 1-x*x
    B = np.zeros((k, len(x))); dB = np.zeros_like(B)                # dB = sqrt(1-x^2) P'
    c = np.sqrt((2*m+1)/2*np.prod([(2*i-1)/(2*i) for i in range(1, m+1)]) if m else .5)
    B[0] = c*s2**(m/2)
    for i in range(1, k):
        l = m+i; f = np.sqrt((4*l*l-1)/(l*l-m*m))
        g = np.sqrt(((l-1)**2-m*m)/(4*(l-1)**2-1)) if i > 1 else 0
        B[i] = f*(x*B[i-1]-(g*B[i-2] if i > 1 else 0))
    for i in range(k):
        l = m+i; q = np.sqrt((2*l+1)/(2*l-1)*(l*l-m*m)) if i else 0
        dB[i] = ((q*B[i-1] if i else 0)-l*x*B[i])/np.sqrt(s2)
    Dt = 1+h.lam*h.a**2*x*x
    return x, wt, B, dB, Dt, s2

def eigen(h, m, w, lmax, ang):
    """w: array; returns the eigenvalues [nw, l-|m|] and the coefficient vectors"""
    x, wt, B, dB, Dt, s2 = ang
    k = lmax-abs(m)+1
    K = (dB*(wt*Dt))@dB.T
    out = np.zeros((len(w), k)); vec = np.zeros((len(w), k, B.shape[0]))
    for i, ww in enumerate(w):
        V = h.Xi**2*(m-h.a*ww*s2)**2/(Dt*s2)+h.mu2*h.a**2*x*x
        e, U = np.linalg.eigh(K+(B*(wt*V))@B.T)
        out[i] = e[:k]; vec[i] = U[:, :k].T
    return out, vec

def matrix_eigenvalues(m, lmax, V, Dt, n=None):
    """eigenvalues of -(Dt (1-x^2) S')' + V S = E S for given functions V, Dt of x; the basis carries the factor (1-x^2)^(m/2)"""
    h = type('H', (), dict(lam=0., a=0.))(); x, wt, B, dB, _, s2 = angular(h, m, 0, lmax, n)
    return np.linalg.eigvalsh((dB*(wt*Dt(x)))@dB.T+(B*(wt*V(x)))@B.T)[:lmax-abs(m)+1]

def potential(h, w, m, E):
    """polynomial coefficient, ascending"""
    w = np.asarray(w, float); n = len(w)
    q = np.zeros((7, n))
    for i in range(5):
        q[i] += E*h.D[i]; q[i+2] += h.mu2*h.D[i]
    k0 = w*h.a**2-h.a*m
    q[0] -= h.Xi**2*k0**2; q[2] -= 2*h.Xi**2*k0*w; q[4] -= h.Xi**2*w*w
    return q

def shift(c, z):
    c = np.array(c, dtype=complex, copy=True); n = c.shape[0]
    for i in range(n-1):
        for j in range(n-2, i-1, -1): c[j] = c[j]+z*c[j+1]
    return c

def frob(h, j, sgn, w, m, pot):
    """local solution at the j-th singular point"""
    rj = h.r[j]; D = shift(h.D, rj)[1:]                               
    p = shift(pot, rj); wj = w-m*h.Om[j]
    sj = 1 if j == 'p' else -1
    rho = 1j*sgn*sj*wj/(2*h.ka[j])
    nw = len(w); A = np.zeros((NT, nw), complex); Vv = np.zeros((NT, nw), complex)
    A[0] = 1/np.sqrt(rj**2+h.a**2); Vv[0] = D[0]*rho*A[0]
    for n in range(1, NT):
        f = np.zeros(nw, complex); g = np.zeros(nw, complex)
        for k in range(1, min(n, 3)+1):
            f -= D[k]*(rho+n-k)*A[n-k]; g -= D[k]*(rho+n-k)*Vv[n-k]
        for k in range(1, min(n, 6)+1): g += p[k]*A[n-k]
        d = D[0]*(rho+n)
        # d A - V = f ;  -p0 A + d V = g
        det = d*d-p[0]
        A[n] = (d*f+g)/det; Vv[n] = (p[0]*f+d*g)/det
    def ev(z, logz):
        pw = np.exp(rho*logz); zz = z**np.arange(NT)
        return pw*(zz@A), pw*(zz@Vv)
    return ev

def step(h, X, V, r0, r1, pot):
    """Taylor continuation from r0 to r1 (complex)"""
    d = np.min(abs(h.sing-r0)); L = abs(r1-r0)
    if L > .4500001*d:
        # adaptive subdivision
        r = r0
        while abs(r1-r) > 1e-14:
            dd = .45*np.min(abs(h.sing-r)); t = r1 if abs(r1-r) <= dd else r+(r1-r)/abs(r1-r)*dd
            X, V = step(h, X, V, r, t, pot); r = t
        return X, V
    D = shift(h.D, r0); p = shift(pot, r0)
    A = [X]; W = [V]; z = r1-r0
    for i in range(70):
        f = W[i].copy(); g = p[0]*A[i]
        for k in range(1, min(i, 4)+1): f -= D[k]*(i-k+1)*A[i-k+1]; g -= D[k]*(i-k+1)*W[i-k+1]
        for k in range(1, min(i, 6)+1): g = g+p[k]*A[i-k]
        A.append(f/(D[0]*(i+1))); W.append(g/(D[0]*(i+1)))
    X = sum(A[i]*z**i for i in range(70)); V = sum(W[i]*z**i for i in range(70))
    return X, V

def wr(a, b): return a[0]*b[1]-a[1]*b[0]
def coth(x): return 1/np.tanh(x)

def modes(h, w, m, E, identity=True):
    pot = potential(h, w, m, E)
    wj = {j: w-m*h.Om[j] for j in 'mpc'}
    di = h.rp-h.rm; dl = min(di, h.rc-h.rp)
    # interior midpoint
    rmid = h.rm+.5*di
    zp = rmid-h.rp
    if di <= 1.6*(h.rc-h.rp): up = frob(h, 'p', -1, w, m, pot)(zp, np.log(-zp))
    else:
        z0 = -.5*(h.rc-h.rp); up = step(h, *frob(h, 'p', -1, w, m, pot)(z0, np.log(-z0)), h.rp+z0, rmid, pot)
    z = rmid-h.rm
    ump = frob(h, 'm', +1, w, m, pot)(z, np.log(z)); umm = frob(h, 'm', -1, w, m, pot)(z, np.log(z))
    a2 = wr(up, ump)/(2j*h.Xi); b2 = -wr(up, umm)/(2j*h.Xi)          # w_- T2 , w_- R2
    # exterior: match at rx = r_+ + dl/2
    z = .5*dl; rx = h.rp+z
    Upm = frob(h, 'p', -1, w, m, pot)(z, np.log(z)); Upp = frob(h, 'p', +1, w, m, pot)(z, np.log(z))
    zc = -.5*(h.rc-h.rp); X = frob(h, 'c', +1, w, m, pot)(zc, np.log(-zc))
    Uc = step(h, *X, h.rc+zc, rx, pot)
    aa = wr(Upm, Uc)/(2j*h.Xi); bb = -wr(Upp, Uc)/(2j*h.Xi)          # w_+/T , w_+ R/T
    q, p, c = wj['m'], wj['p'], wj['c']
    x, y, zz = np.pi*q/h.ka['m'], np.pi*p/h.ka['p'], np.pi*c/h.ka['c']
    R = bb/aa; tau = c*p/abs(aa)**2
    T2, R2 = a2/q, b2/q
    A, B = q/p*abs(T2)**2, q/p*abs(R2)**2
    n = -coth(x)+coth(y)*(B+abs(R)**2*A)+2/np.sinh(y)*(q/p)*(R*T2*R2).real+coth(zz)*tau*A
    res = dict(E=q*n, tau=tau, A=A, B=B, a=aa, a2=a2, q=q, p=p, c=c,
               main=abs(a2)**2*c*(coth(zz)-np.sign(q))/abs(aa)**2,
               chk=np.max(abs(A-B-1)/(1+abs(A)))+np.max(abs((1-abs(R)**2)-tau)/(1+abs(tau))))
    if not res['chk'] < 1e-6: raise ArithmeticError('double precision lost: internal check %.1e' % res['chk'])
    if identity:
        j = {}
        r1 = h.rm-.45*min(di, h.rm-h.ro)
        for s in (1, -1):
            mid = .5*(h.rm+h.rp); top = mid+1j*s*.9*di
            Y = Uc; pts = [rx, h.rp+.5*dl+1j*s*.6*di, top, r1+1j*s*.6*di, r1]
            for u0, u1 in zip(pts, pts[1:]): Y = step(h, *Y, u0, u1, pot)
            j[s] = (np.conj(Y[0])*Y[1]).imag/h.Xi
        N = abs(a2)**2*c*coth(zz)-.5*c*p*q*(coth(x)+coth(y))+p*q*(j[1]-j[-1])/(4*np.sinh(x)*np.sinh(y))
        res['Eid'] = N/abs(aa)**2
        res['terms'] = (abs(a2)**2*c*coth(zz)/abs(aa)**2, -.5*c*p*q*(coth(x)+coth(y))/abs(aa)**2, p*q*(j[1]-j[-1])/(4*np.sinh(x)*np.sinh(y))/abs(aa)**2)
    return res

def amax(Lam):
    """largest a with three positive roots (M = 1), by bisection"""
    lo, hi = .5, 1.3
    for _ in range(60):
        a = .5*(lo+hi); l = Lam/3
        r = P.polyroots([a*a, -2, 1-l*a*a, 0, -l]); ok = np.sum((abs(r.imag) < 1e-9) & (r.real > 0)) == 3
        lo, hi = (a, hi) if ok else (lo, a)
    return lo
