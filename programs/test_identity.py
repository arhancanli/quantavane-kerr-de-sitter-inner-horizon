"""Theorems 1 and 2: e_lm(w) (A) from its definition and (B) from the identity, and the elementary lower bound.
Points where both values are below 1e-50 are at the truncation level of the series and are not compared."""
import numpy as np, double as d, multi as M
from report import Report
R = Report(); rng = np.random.default_rng(5); n = neg = bad = 0; worst = 0.; det = dict(swapped=0., no_tau=0., wrong_sign=0.); alarm = 0; big = 0.
for a, L, mu in (('0.9', '0.1', '0.0666666666666666666666'), ('0.6', '0.02', '0'), ('0.98', '0.1', '0.5')):
    h = M.Quartic('1', a, L, mu); k = d.Quartic(1., float(a), float(L), float(mu))
    for l in (0, 1, 2, 3, 5, 8, 12):
        for m in sorted({0, 1, l//2, l-1, l}):
            if not 0 <= m <= l: continue
            c = [m*k.Om['m'], m*k.Om['p'], m*k.Om['c'], m*(k.Om['p']+k.Om['c'])/2]
            ws = [c[0]+rng.normal()*.1, c[1]+rng.normal()*.1, c[2]-rng.random()*.1, c[3]+.0007, rng.normal()*.3*(l+1)]
            E, _ = d.eigen(k, m, np.array(ws), l, d.angular(k, m, 0, l))
            for w, e in zip(ws, E[:, l-m]):
                r = M.coefficients(h, float(w), m, float(e)); n += 1; neg += r['tau'] < 0; s = abs(r['E'])
                bad += r['E'] < r['main']-r['loss']-1e-12*abs(r['main'])-1e-50 or r['main'] < 0
                alarm += r['E'] < r['main']-1e-12*abs(r['main'])-1e-50
                if s > 1e-50:
                    worst = max(worst, abs(r['E']-r['Eid'])/s); big = max(big, max(map(abs, r['terms']))/s)
                    for t in det: det[t] = max(det[t], abs(r[t]-r['Eid'])/s)
print('%d points, %d of them with opposite signs of the outer exponents; largest single term / result = %.0e' % (n, neg, big))
R.value('points, points with opposite signs', '%d, %d' % (n, neg)); R.value('largest relative difference (A)/(B)', '%.1e' % worst); R.value('largest single term of (B) / result', '%.0e' % big)
R.check('(A) = (B), worst relative difference %.1e' % worst, worst < 1e-9)
R.check('lower bound, violations: %d' % bad, bad == 0)
R.control('the two continuation paths exchanged', det['swapped'] > 1e-3)
R.control('one term of (B) left out', det['no_tau'] > 1e-3)
R.control('sign of the interference term reversed in (A)', det['wrong_sign'] > 1e-3)
R.control('lower bound without its negative term (violations: %d)' % alarm, alarm > 0)
k = d.Quartic(1., .9, .1, .2/3); w2 = 0
for m in (0, 1, -1, 2):
    w = np.concatenate([k.Om['m']*m+np.array([-.7, -.1, .017, .33]), [m*(k.Om['p']+k.Om['c'])/2+.001]]); E, _ = d.eigen(k, m, w, 3, d.angular(k, m, 0, 3))
    for l in range(abs(m), 4): r = d.modes(k, w, m, E[:, l-abs(m)]); w2 = max(w2, np.max(abs(r['E']-r['Eid'])))
R.check('the same in double precision, indices up to 3 (%.1e)' % w2, w2 < 1e-8)
try:
    k = d.Quartic(1., 1., 1/30, 2/90); w = np.array([9.]); d.modes(k, w, 8, d.eigen(k, 8, w, 8, d.angular(k, 8, 0, 8))[0][:, 0]); stop = False
except ArithmeticError: stop = True
R.control('double precision outside its range stops with an error', stop)
R.end()
