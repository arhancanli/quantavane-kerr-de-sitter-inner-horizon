"""K(theta) and its lower bound (the main terms of Theorem 4) at cos(theta) = 0, 0.7, 1 close to the extremal rotation, massless field, M = 1.
usage: Lambda lmax nodes delta ...   (a = a_max - delta, delta decreasing).  Floating point with adapted precision, no error bounds."""
import sys, time, numpy as np, double as d
from sums import total
from report import Report
R = Report(); L, lm, n = eval(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); am = d.amax(L); t0 = time.time(); X = [0., .7, 1.]; print('Lambda = %.3g, a_max = %.7f, l <= %d' % (L, am, lm)); V = []; P = []; B = []
for x in map(float, sys.argv[4:]):
    o, b, k = total(am-x, L, 0., lm, n, X); V.append(o[0]); P.append(o[1]); B.append(b)
    print('a_max - a = %.1e  kappa %.2e %.2e %.2e  %.0f s' % (x, k.ka['m'], k.ka['p'], k.ka['c'], time.time()-t0), flush=True)
    for i, c in enumerate(X): R.value('Lambda = %.4g, a_max - a = %.0e, cos(theta) = %.1f' % (L, x, c), '%+.3e, main terms %.3e' % (o[0, i], o[1, i]))
    print('   parts by l at cos(theta) = 0: '+' '.join('%.1e' % t for t in b), flush=True)
R.check('positive at cos(theta) = 0 and 0.7 at the last distance', min(V[-1][:2]) > 0)
R.check('last value = main terms within 2 percent', all(abs(V[-1][i]/P[-1][i]-1) < .02 for i in range(3)))
R.check('parts decrease from l = 3 on, last ratio below 0.7', all(B[-1][i+1] < B[-1][i] for i in range(3, lm)) and B[-1][lm] < .7*B[-1][lm-1])
R.check('axis at least 100 times smaller than the equator', abs(V[-1][2]) < .01*V[-1][0])
R.control('at the first distance the main terms alone are off by more than 10 percent', abs(V[0][0]/P[0][0]-1) > .1)
R.end()
