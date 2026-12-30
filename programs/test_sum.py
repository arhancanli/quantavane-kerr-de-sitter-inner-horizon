"""Sum over l, m and integral over w of the (v,v) component of U - C at pairs (r, r') -> r1, against the sum of the limits; usage: test_sum.py COS LMAX
COS = cosine of the polar angle (1: only m = 0 contributes).  Composite Gauss-Legendre rule, the same nodes for all r."""
import sys, time
from multiprocessing import Pool
from core import *
from report import Report
X = float(sys.argv[1]); LMAX = int(sys.argv[2]); h = Quartic('.5', '1', '3', '0.6666666666666666666667'); wall = arb('.45')
PAIRS = [(e, e) for e in ('0.1', '1e-2', '1e-3', '1e-5', '1e-8', '1e-12')]+[(e, str(2*float(e))) for e in ('0.05', '1e-3', '1e-5', '1e-8', '1e-12')]
SHIFT = float(np.log(2)/(2*float(h.kap['m'])))                      # r_*(eps) - r_*(2 eps) -> SHIFT
c0 = float(h.Xi)/(8*np.pi**2); A1 = float(h.A['m'])
def nodes(m, n, width=.12):
    """w1 from the lowest threshold minus 1.3 to 1.3; for m = 0 only w1 > 0 (even integrand)"""
    lo = min(0, m*(h.f['c']-h.f['m']))-1.3 if m else 0.; x, g = np.polynomial.legendre.leggauss(n); k = int(np.ceil((1.3-lo)/width)); d = (1.3-lo)/k
    return [(lo+d*(i+.5)+d/2*a, d/2*b) for i in range(k) for a, b in zip(x, g)]
def one(t):
    l, m, w1, g = t; o = Mode(h, l, m, w1, wall, xs=(X,)); f = c0/2*2*g*o.S2[0]          # factor 2: (w,m) and (-w,-m), or w and -w
    pts = {e: o.at(e)['v'] for p in PAIRS for e in p}; T = [f*float(form(o.G[0], pts[a], pts[b]).real) for a, b in PAIRS]
    bad = f*float(form(o.U, pts['1e-5'], pts['1e-5']).real)
    return l, m, w1, o.tau, T, f*o.e/A1, f*o.e/A1*np.cos(w1*SHIFT), bad, o.err
def total(n, P, lmax):
    ms = range(lmax+1) if abs(X) < 1 else (0,); jobs = [(l, m, w, g) for m in ms for l in range(m, lmax+1) for w, g in nodes(m, n)]
    return P.map(one, jobs, chunksize=8)
if __name__ == '__main__':
    R = Report(); T0 = time.time()
    with Pool() as P:
        res = total(6, P, LMAX); chk = total(9, P, 1)
    T = np.zeros((LMAX+1, len(PAIRS))); K = np.zeros((LMAX+1, 2)); U = 0.; opp = 0.; ab = 0.
    for l, m, w, tau, t, k, ks, u, _ in res: T[l] += t; K[l] += (k, ks); U += u; opp += k*(tau < 0); ab += abs(k)
    print('cos %.3f, %d modes; pairs (r-r1, r\'-r1):' % (X, len(res)), ' '.join('(%s,%s)' % p for p in PAIRS))
    for l in range(LMAX+1): print('l %2d limit %.4e | %.4e  values %s' % (l, K[l, 0], K[l, 1], ' '.join('%.3e' % v for v in T[l])), flush=True)
    tot = T.sum(0); lim = K.sum(0); target = np.array([lim[0] if a == b else lim[1] for a, b in PAIRS]); M = np.abs(T).max(1)
    print('sum of limits K = %.6e (r = r\'), %.6e (r\' - r1 = 2(r - r1)); part of the modes with tau < 0: %.3e' % (*lim, opp)); print('sums at the pairs:', ' '.join('%.5e' % v for v in tot))
    q = lambda r, f: sum(f(x[5]) for x in r if x[0] <= 1); dq = abs(q(res, float)-q(chk, float))/q(chk, abs)
    R.check('quadrature, l <= 1: 6 against 9 nodes, difference / sum|terms| = %.1e' % dq, dq < 1e-4)
    R.check('energy relations of the connection coefficients, worst %.0e' % max(x[8] for x in res), max(x[8] for x in res) < 1e-25)
    for j, (a, b) in enumerate(PAIRS):
        if float(a) <= 1e-8: R.check('pair (%s,%s): |sum - limit| / sum|terms| = %.1e' % (a, b, abs(tot[j]-target[j])/ab), abs(tot[j]-target[j]) < 1e-5*ab)
    d = [abs(tot[PAIRS.index((e, e))]-lim[0]) for e in ('1e-2', '1e-3', '1e-5', '1e-8')]
    R.check('distance to the limit decreases: '+' '.join('%.1e' % v for v in d), d[1] > d[2] > d[3])
    R.check('terms l = %d, %d at every pair below 20 percent of the largest term' % (LMAX-1, LMAX), max(M[-1], M[-2]) < .2*M.max())
    if abs(X) < 1: R.check('modes with tau < 0 contribute', abs(opp) > 0)
    R.control('form U alone in place of U - C (value at 1e-5: %.2e)' % U, abs(U-lim[0]) > 10*abs(lim[0]))
    if abs(lim[1]/lim[0]-1) > 1e-3: R.control('limit for r != r\' used at r = r\'', abs(tot[PAIRS.index(('1e-12', '1e-12'))]-lim[1]) > 1e-4*abs(lim[0]))
    print('time %.0f s' % (time.time()-T0)); R.end()
