"""Radial solutions with python-flint (240 bits or more, midpoints only: no error bounds): power series for D X' = V, D V' = Q X with D = Delta(r) and
Q = Pi(r) of the paper; reflection and transmission coefficients, e_lm(w) from its definition and from the identity. No code in common with double.py."""
import math
from flint import acb, arb, ctx
ctx.prec = 240
I = acb(0, 1)
def md(x): return acb(x.real.mid(), x.imag.mid())
def f(x): return float(x.real.mid()) if isinstance(x, acb) else float(x.mid())

class Quartic:
    def __init__(s, M, a, Lam, mu2):
        M, a, Lam, mu2 = [arb(str(t)) if not isinstance(t, arb) else t for t in (M, a, Lam, mu2)]
        s.a, s.lam, s.mu2 = a, Lam/3, mu2; s.Xi = 1+s.lam*a*a
        s.D = [a*a, -2*M, 1-s.lam*a*a, arb(0), -s.lam]
        lo = []
        import numpy as np
        for x in sorted(np.roots([float(c) for c in s.D[::-1]]).real):
            r = arb(float(x))
            for _ in range(9): r = arb((r-s.d(r)/s.dd(r)).mid())
            lo.append(r)
        s.ro, s.rm, s.rp, s.rc = lo; s.sing = [acb(t) for t in lo]
        s.r = dict(m=s.rm, p=s.rp, c=s.rc)
        s.Om = {j: a/(x*x+a*a) for j, x in s.r.items()}
        s.ka = {j: abs(s.dd(x))/(2*s.Xi*(x*x+a*a)) for j, x in s.r.items()}
    def d(s, r): return s.D[0]+r*(s.D[1]+r*(s.D[2]+r*r*s.D[4]))
    def dd(s, r): return s.D[1]+r*(2*s.D[2]+4*r*r*s.D[4])

def taylor(c, z):
    c = [acb(t) for t in c]; n = len(c)
    for i in range(n-1):
        for j in range(n-2, i-1, -1): c[j] += z*c[j+1]
    return c

class Mode:
    def __init__(s, h, w, m, E):
        if h is None: return
        s.h = h; s.w, s.m, s.E = arb(w) if not isinstance(w, arb) else w, m, arb(E)
        k0 = s.w*h.a**2-h.a*m; X2 = h.Xi**2; p = [s.E*t for t in h.D]+[arb(0)]*2
        for i in range(5): p[i+2] += h.mu2*h.D[i]
        p[0] -= X2*k0**2; p[2] -= 2*X2*k0*s.w; p[4] -= X2*s.w**2
        s.p = p; s.wj = {j: s.w-m*h.Om[j] for j in 'mpc'}
    def series(s, r0, z, rho, A0, V0):
        """sum of the local series at r0, evaluated at r0+z; rho = None: ordinary point"""
        h = s.h; D = taylor(h.D, acb(r0)); p = taylor(s.p, acb(r0)); reg = rho is None
        if not reg: D = D[1:]
        A0, V0, z = md(acb(A0)), md(acb(V0)), md(z); D = [md(t) for t in D]; p = [md(t) for t in p]; A = [A0]; V = [V0]; zn = acb(1); X = acb(A0); W = acb(V0); small = 0; n = 0
        while small < 6:
            n += 1; zn *= z
            if reg:
                i = n-1; u = acb(0); g = acb(0)
                for k in range(1, min(i, 4)+1): u -= D[k]*(i-k+1)*A[i-k+1]; g -= D[k]*(i-k+1)*V[i-k+1]
                u += V[i]
                for k in range(0, min(i, 6)+1): g += p[k]*A[i-k]
                A.append(md(u/(D[0]*n))); V.append(md(g/(D[0]*n)))
            else:
                u = acb(0); g = acb(0)
                for k in range(1, min(n, 3)+1): u -= D[k]*(rho+n-k)*A[n-k]; g -= D[k]*(rho+n-k)*V[n-k]
                for k in range(1, min(n, 6)+1): g += p[k]*A[n-k]
                d = D[0]*(rho+n); det = d*d-p[0]
                A.append(md((d*u+g)/det)); V.append(md((p[0]*u+d*g)/det))
            tx, tv = A[n]*zn, V[n]*zn; X = md(X+tx); W = md(W+tv)
            small = small+1 if (f(abs(tx))+f(abs(tv))) < 1e-55*(f(abs(X))+f(abs(W))) else 0
            if n > 200000: raise ArithmeticError('series does not converge')
        return X, W
    def endpoint(s, j, sg, z):
        """local solution at the j-th singular point"""
        h = s.h; rho = acb(0, 1)*sg*(1 if j == 'p' else -1)*s.wj[j]/(2*h.ka[j])
        A0 = acb(1/(h.r[j]**2+h.a**2).sqrt()); D1 = acb(h.dd(h.r[j]))
        X, W = s.series(h.r[j], acb(z), rho, A0, D1*rho*A0); ph = (rho*acb(abs(z)).log()).exp()
        return X*ph, W*ph
    def go(s, X, V, path):
        r = md(acb(path[0])); X, V = md(X), md(V)
        for t in path[1:]:
            t = md(acb(t))
            while True:
                q = arb(f(min((abs(r-c) for c in s.h.sing), key=f))*.4); L = f(abs(t-r))
                if L < 1e-60: break
                e = t if L <= f(q) else r+(t-r)*(f(q)/L)
                e = md(e); X, V = s.series(r, e-r, None, X, V); X, V, r = md(X), md(V), e
        return X, V

def W(a, b): return a[0]*b[1]-a[1]*b[0]
def coth(x): return x.cosh()/x.sinh()

def coefficients(h, w, m, E, identity=True):
    """the coefficients and both forms of the combination; the working precision grows with the exponents, because the terms of the
    local series grow like exp(const * exponent)"""
    r = max(abs(float(w)-m*f(h.Om[j]))/(2*f(h.ka[j])) for j in 'mpc'); ctx.prec = 240+int(5*r)
    M = Mode(h, w, m, E); q, p, c = (M.wj[j] for j in 'mpc'); K = 2*I*h.Xi; pi = arb.pi()
    di = h.rp-h.rm; de = h.rc-h.rp; dm = h.rm-h.ro
    zi = di/3; ze = arb(min(f(di), f(de)))/3; zc = arb(min(f(de), f(h.rc)))/3; rx = h.rp+ze
    st = lambda j, sg, z, end: M.go(*M.endpoint(j, sg, z), [h.r[j]+z, end])
    mid = h.rm+di/2
    up = st('p', -1, -zi, mid); a2 = W(up, st('m', 1, zi, mid))/K; b2 = -W(up, st('m', -1, zi, mid))/K
    Uc = st('c', 1, -zc, rx); aa = W(M.endpoint('p', -1, ze), Uc)/K; bb = -W(M.endpoint('p', 1, ze), Uc)/K
    x, y, z = pi*q/h.ka['m'], pi*p/h.ka['p'], pi*c/h.ka['c']; R = bb/aa; N2 = lambda t: abs(t)**2
    tau = c*p/N2(aa); T2, R2 = a2/q, b2/q
    n = -coth(x)+coth(y)*(q/p)*(N2(R2)+N2(R*T2))+2/y.sinh()*(q/p)*(R*T2*R2).real+coth(z)*tau*(q/p)*N2(T2)
    out = dict(E=f(q*n), p1=f(q*coth(y)*(q/p)*(N2(R2)+N2(R*T2))), p2=f(q*2/y.sinh()*(q/p)*(R*T2*R2).real), p2i=f(q*2/y.sinh()*(q/p)*(R*T2*R2).imag), p3=f(q*coth(z)*tau*(q/p)*N2(T2)), p4=f(-q*coth(x)), tau=f(tau), R2=f(N2(R2)), T2=f(N2(T2)), a=f(abs(aa)), loss=2*abs(f(q))/math.expm1(min(700, 2*abs(f(x)))),
               main=f(N2(a2)*c*(coth(z)-(1 if f(q) > 0 else -1))/N2(aa)), main_p=f(N2(a2)*c*(coth(z)-(1 if f(p) > 0 else -1))/N2(aa)), w=(f(q), f(p), f(c)), cx=[complex(f(t.real), f(t.imag)) for t in (acb(R), acb(T2), acb(R2), acb(p/aa))])
    if identity:
        dl = min(f(di), f(dm)); r1 = h.rm-dl*.4; j = {}
        H = arb(.7*f(di))
        for s in (1, -1):
            path = [rx, acb(rx, s*H), acb(mid, s*H), acb(r1, s*H), r1]
            Y = M.go(*Uc, path); j[s] = (Y[0].conjugate()*Y[1]).imag/h.Xi
        t = (N2(a2)*c*coth(z)/N2(aa), -c*p*q*(coth(x)+coth(y))/2/N2(aa), p*q*(j[1]-j[-1])/(4*x.sinh()*y.sinh())/N2(aa))
        out['Eid'] = f(sum(t)); out['terms'] = [f(v) for v in t]; out['swapped'] = f(t[0]+t[1]-t[2]); out['no_tau'] = f(t[0]+t[2]); out['wrong_sign'] = out['E']-2*out['p2']
    return out

def angular_root(h, m, w, start, odd, tol=1e-30):
    """root E near start of the condition S'(x=0) = 0 (odd = 0) or S(x=0) = 0 (odd = 1) for the solution that is regular at x = 1,
    computed from its power series at x = 1; secant method. The terms of the series are up to exp(const (a|w| + m)) times larger than the
    sum, so the precision grows with a|w| + m (240 bits alone give only 8 digits at a|w| = 100, m = 118)"""
    old = ctx.prec; ctx.prec = 240+int(4*(abs(f(h.a)*float(w))+m))
    a, lam, X, mu2, w = h.a, h.lam, h.Xi, h.mu2, arb(w); b = lam*a*a
    g = type('G', (), {})(); g.D = [arb(1), arb(0), b-1, arb(0), -b]; e0 = X*(m-a*w); e2 = X*a*w      # X (m - a w (1-x^2)) = e0 + e2 x^2
    def F(E):
        M = Mode(None, 0, 0, 0); M.h = g; p = [-E*t for t in g.D]+[arb(0)]*2
        for i in range(5): p[i+2] += mu2*a*a*g.D[i]
        p[0] += e0*e0; p[2] += 2*e0*e2; p[4] += e2*e2; M.p = p
        S, V = M.series(arb(1), acb(-1), acb(arb(m)/2), acb(1), acb(-2*X*arb(m)/2)); return arb((S if odd else V).real.mid())
    E0, E1 = arb(start), arb(start)*(1+arb('1e-9'))+arb('1e-9'); F0, F1 = F(E0), F(E1)
    for _ in range(40):
        E2 = arb((E1-F1*(E1-E0)/(F1-F0)).mid()); E0, F0, E1, F1 = E1, F1, E2, F(E2)
        if abs(f(E1-E0)) < tol*(1+abs(f(E1))) or f(F1) == f(F0): break
    ctx.prec = old
    return f(E1)
