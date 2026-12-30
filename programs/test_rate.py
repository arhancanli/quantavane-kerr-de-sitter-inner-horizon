"""Decay of e_lm with l along m = l at w_- = 0 against the zeros of Pi (Remark on the size of c).
usage: a Lambda l_1 l_2 ... (increasing; the slope is taken from the last two)"""
import sys, math, numpy as np, double as d, multi as M
from report import Report
P = np.polynomial.polynomial
def height(k, w, m, E):
    """2 int sqrt(Q)/D dr from r_- to the zero of Q in the closed upper half plane with the smallest positive real part of the integral"""
    q = np.trim_zeros(d.potential(k, np.array([w]), m, np.array([E]))[:, 0], 'b'); best = None
    for t in P.polyroots(q):
        if abs(t.imag) < 1e-9: t = complex(t.real, 0.)
        if t.imag < 0 or t.real > k.rm-1e-6 and t.imag == 0 or t.real < k.ro: continue
        n = 40000; u = (np.arange(n)+.5)/n; r = k.rm+(t-k.rm)*u*u; f = P.polyval(r, q).astype(complex); g = np.sqrt(abs(f))*np.exp(.5j*np.unwrap(np.angle(f)))
        v = g/P.polyval(r, k.D)*2*u*(t-k.rm)/n; S = 2*v.sum()*(1 if v[:400].sum().real > 0 else -1)
        if best is None or S.real < best[0].real-1e-6*(1+S.real) or (t.imag == 0 and t.real > best[1].real and S.real < best[0].real*(1+1e-6)): best = (S, t)
    return best
R = Report(); a, L = float(sys.argv[1]), eval(sys.argv[2]); ls = list(map(int, sys.argv[3:])); k = d.Quartic(1., a, L, 0.); h = M.Quartic('1', repr(a), repr(L), '0')
Om = k.Om['m']; c = height(k, Om, 1, k.Xi**2*(1-a*Om)**2)[0].real; y = []; pr = []
print('a = %g, Lambda = %g: limit constant c = %.5f per unit of l' % (a, L, c))
for l in ls:
    w = l*Om+1e-7; E = float(d.eigen(k, l, np.array([w]), l, d.angular(k, l, 0, l))[0][0, 0]); e = M.coefficients(h, w, l, E, identity=False)['E']
    S, t = height(k, w, l, E); y.append(-math.log(abs(e)*math.pi/k.ka['m'])); pr.append(S.real)
    s = '   zero at %.3f + %.3f i' % (t.real, t.imag)
    if t.imag > 0: g = math.cos(S.imag); p = S.real-math.log(abs(g)); s += '   with phase: %.3f' % p
    print('  l = m = %3d   e = %+.3e   -ln(|e| pi/kappa) = %8.4f   real part %8.4f' % (l, e, y[-1], S.real)+s, flush=True)
s = (y[-1]-y[-2])/(ls[-1]-ls[-2]); sp = (pr[-1]-pr[-2])/(ls[-1]-ls[-2]); print('slope between the last two: %.5f; from the zeros of Q: %.5f; limit constant %.5f' % (s, sp, c))
R.value('limit constant for a = %g, Lambda = %g' % (a, L), '%.5f' % c); R.value('slope between l = %d and %d; from the zeros of Q' % (ls[-2], ls[-1]), '%.5f; %.5f' % (s, sp)); env = max(math.exp(u-v) for u, v in zip(pr, y)); print('largest value of |e| pi/kappa times exp(real part): %.2f' % env); R.check('envelope: at most 2', env < 2)
R.check('slope = slope from the zeros of Q within 3 percent', abs(s/sp-1) < .03); R.check('slope = limit constant within 5 percent', abs(s/c-1) < .05)
S2 = [height(k, l*Om+1e-7, l, 1.2*float(d.eigen(k, l, np.array([l*Om+1e-7]), l, d.angular(k, l, 0, l))[0][0, 0]))[0].real for l in ls[-2:]]
R.control('separation constant 20 percent too large', abs(s/((S2[1]-S2[0])/(ls[-1]-ls[-2]))-1) > .05)
R.end()
