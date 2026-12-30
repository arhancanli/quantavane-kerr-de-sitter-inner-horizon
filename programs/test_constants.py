"""(A) exact fractions: lower bound for the limit of n c_n, 3n(n+1)c_n = 4(n^2-4)c_{n-1} - (n^2-n-8)c_{n-2}; this is a step in the proof of Theorem 6.
(B) slope of an eigenvalue relation at the corner. (C) gaps of angular eigenvalues of equal parity. (B), (C) in floating point, not used in proofs."""
from fractions import Fraction as F
import numpy as np, double as d
from scipy.optimize import brentq
from report import Report
R = Report()
def lower(k):
    c = [F(1), F(-2)]
    for n in range(2, 41): c.append((4*(n*n-4)*c[n-1]-(n*n-n-k)*c[n-2])/(3*n*(n+1)))
    t = [n*x for n, x in enumerate(c)]; mono = all(0 < t[n+1] <= t[n] for n in range(3, 40)); n0 = 20
    return t[n0]-F(3, 2)*((t[n0-1]-t[n0])/3+2*t[n0]/(n0-1)), mono
L, mono = lower(8); print('exact lower bound %.4f' % L); R.check('sequence positive and decreasing from n = 3', mono); R.check('limit > 1/20', L > F(1, 20)); R.value('exact lower bound', '%.4f' % L); R.check('lower bound > 0.068', L > F(68, 1000))
L2, mono2 = lower(2); R.control('recursion with 2 in place of 8: argument must fail', not (mono2 and L2 > F(1, 20)))
def slope(al, wrong=0.):
    lam = (1-al)/(3+al); k1 = 1-lam*al-2*al+wrong*al; h = type('H', (), dict(lam=lam, a=al**.5, Xi=1+lam*al, mu2=0.))()
    def E(l, t): h.mu2 = t; return d.eigen(h, 0, np.zeros(1), 4, d.angular(h, 0, 0, 4))[0][0, l]
    m1 = brentq(lambda t: E(1, t)+t, -3, -1); return (-(E(0, m1)+m1)/k1-2)/al
s = [slope(x) for x in (.0025, .00125)]; lim = 2*s[1]-s[0]; print('slopes %.4f %.4f, extrapolated %.4f, expected 64/15 = %.4f' % (s[0], s[1], lim, 64/15))
R.check('slope 64/15 (3 decimals)', abs(lim-64/15) < 1e-3); R.value('extrapolated slope, expected 64/15 = 4.2667', '%.4f' % lim); s = [slope(x, .1) for x in (.0025, .00125)]; R.control('one coefficient changed by 0.1', abs(2*s[1]-s[0]-64/15) > 1e-2)
h = d.Quartic(1., .9, .1, 0.); g = []; g1 = []
for t in (-1., 0., 1.):
    h.mu2 = t; e = d.eigen(h, 0, np.array([0, .5, 1, 2, 5, 10, 20, 40.]), 40, d.angular(h, 0, 0, 40, n=120))[0]; g.append((e[:, 2:]-e[:, :-2]).min()); g1.append((e[:, 1:]-e[:, :-1]).min())
print('smallest gap: equal parity %.2f, all neighbours %.1e' % (min(g), min(g1))); R.check('gap of equal parity > 5', min(g) > 5); R.value('smallest gap of equal parity', '%.2f' % min(g)); R.control('without the parity condition the gap closes', min(g1) < 1e-3)
R.end()
