"""Sums over (l, m) and integrals over w: K(theta), formula (2) of the paper, and the sum of the main terms of the lower bound (4)."""
import numpy as np, double as d, multi as M
def legendre(m, n, x):
    """orthonormal associated Legendre functions of order m at x, first n"""
    c = np.sqrt((2*m+1)/2*np.prod([(2*i-1)/(2*i) for i in range(1, m+1)]) if m else .5); B = [c*(1-x*x)**(m/2)]
    for i in range(1, n):
        l = m+i; f = np.sqrt((4*l*l-1)/(l*l-m*m)); g = np.sqrt(((l-1)**2-m*m)/(4*(l-1)**2-1)) if i > 1 else 0; B.append(f*(x*B[i-1]-(g*B[i-2] if i > 1 else 0)))
    return np.array(B)
def total(a, L, mu2, lmax, n, xs, mmax=None, qtop=3.2):
    """returns arrays [sum of all, sum of the leading positive parts] for every x in xs, and the parts by l at xs[0]"""
    k = d.Quartic(1., a, L, mu2); h = M.Quartic('1', repr(a), repr(L), repr(mu2)); x, g = np.polynomial.legendre.leggauss(n); u = (x+1)/2
    pre = k.Xi/(8*np.pi**2*(k.rm**2+a*a)); out = np.zeros((2, len(xs))); byl = np.zeros(lmax+1)
    for m in range(0, (lmax if mmax is None else mmax)+1):
        ang = d.angular(k, m, 0, lmax); B = np.array([legendre(m, ang[2].shape[0], t) for t in xs])
        for l in range(m, lmax+1):
            parts = [(1, qtop*max(k.ka['m'], k.ka['c'] if m == 0 else 0)*(1+.2*l))]
            if m: parts.append((-1, m*(k.Om['m']-k.Om['c'])+4*k.ka['c']+2*k.ka['m']))
            for s, top in parts:
                q = s*top*u*u; wt = g*top*u; w = q+m*k.Om['m']; E, v = d.eigen(k, m, w, lmax, ang); S2 = (v[:, l-m, :]@B.T)**2
                r = [M.coefficients(h, float(t), m, float(e), identity=False) for t, e in zip(w, E[:, l-m])]
                y = pre*(wt*np.array([t['E'] for t in r]))@S2; out[0] += y; out[1] += pre*(wt*np.array([t['main'] for t in r]))@S2; byl[l] += y[0]
    return out, byl, k
