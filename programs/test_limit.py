"""K on the axis when the inner and the event horizon approach each other (Theorem 4), and the printed value for Kerr of arXiv:2203.08502 (at small Lambda)."""
import sys, time, numpy as np, double as d
from sums import total
from report import Report
R = Report(); t0 = time.time()
def run(L, mu, a, n=26, lmax=3): o, b, k = total(a, L, mu*L, lmax, n, [1.], mmax=0); print('  L = %-10.3g a = %.6f  value %+.4e  leading part %.4e  %.0f s' % (L, a, o[0, 0], o[1, 0], time.time()-t0), flush=True); R.value('L = %.4g, mu = %.3g L, a = %.6f' % (L, mu, a), '%+.4e, leading part %.4e' % (o[0, 0], o[1, 0])); return o[0, 0], o[1, 0]
v, _ = run(1e-5, 0., .8); print('reference 3.013e-05 (arXiv:2203.08502, Lambda = 0)'); R.check('printed reference value within 1 percent', abs(v/3.013e-5-1) < .01)
R.control('factor 2 in the normalisation', abs(2*v/3.013e-5-1) > .01)
for L, mu in ((1/30, 2/3), (1/100, 2/3), (1/30, 0.), (1/270, 2/3)):
    am = d.amax(L); s = [run(L, mu, am-x) for x in (3e-2, 1e-3, 1e-5)]
    R.check('L = %.4g, mu = %.2g: negative at 0.03, positive at 1e-3 and 1e-5' % (L, mu), s[0][0] < 0 < s[1][0] and s[2][0] > 0); R.check('   last value = leading part within 1 percent', abs(s[2][0]/s[2][1]-1) < .01)
R.control('at 0.03 the leading part alone gives the wrong sign', s[0][0] < 0 < s[0][1])
R.end()
