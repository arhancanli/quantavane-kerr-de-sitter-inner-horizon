"""Angular eigenvalues: matrix method against power series, against a library routine and against a printed value."""
import numpy as np, double as d, multi as M
from scipy.special import obl_cv
from report import Report
R = Report(); worst = 0; wrong = 1e9; n = 0
for a, L, mu in ((.9, .1, .2/3), (.6, .02, 0.), (1., 1/30, 2/90), (.7, 1/100, 2/300)):
    k = d.Quartic(1., a, L, mu); h = M.Quartic('1', repr(a), repr(L), repr(mu))
    for l, m in ((0, 0), (1, 0), (1, 1), (3, 2), (4, 0), (6, 6), (9, 4), (12, 12), (60, 60), (120, 118)):
        for w in (-1.3, .2, m*k.Om['m'], 5.):
            e = d.eigen(k, m, np.array([w]), l, d.angular(k, m, 0, l))[0][0, l-m]; s = M.angular_root(h, m, w, float(e), (l-m) % 2)
            worst = max(worst, abs(s-e)/(1+abs(e))); n += 1
            e2 = d.eigen(k, m, np.array([w*1.01]), l, d.angular(k, m, 0, l))[0][0, l-m]; wrong = min(wrong, abs(s-e2)/(1+abs(e))) if abs(w) > 1 else wrong
print('matrix method against series: worst relative difference %.1e at %d points' % (worst, n))
R.check('matrix method = power series (1e-11)', worst < 1e-11); R.value('largest relative difference matrix method / power series', '%.1e at %d points, l up to 120' % (worst, n))
R.control('second parameter shifted by one percent', wrong > 1e-6)
x = d.matrix_eigenvalues(2, 4, lambda x: 4/(1-x*x)-10*(1-x*x), lambda x: 1+0*x)[2]
print('printed value 13.97907345 (NIST Digital Library of Mathematical Functions, 30.16(i): m = 2, n = 4, parameter 10); here %.8f' % x)
R.check('printed eigenvalue, 8 decimals', abs(x-13.97907345) < 6e-9); R.value('eigenvalue printed as 13.97907345', '%.8f' % x)
y = d.matrix_eigenvalues(2, 4, lambda x: 4/(1-x*x)+10*(1-x*x), lambda x: 1+0*x)[2]; R.control('sign of the parameter reversed', abs(y-13.97907345) > 1e-3)
h0 = d.Quartic(1., .9, 1e-12, 0.); w2 = 0
for l, m, c in ((0, 0, 1.), (1, 1, 2.), (3, 2, .5), (5, 0, 4.), (6, 5, 3.)):
    e = d.eigen(h0, m, np.array([c/.9]), l, d.angular(h0, m, 0, l))[0][0, l-m]; w2 = max(w2, abs(e-(obl_cv(m, l, c)+c*c-2*m*c)))
print('against scipy.special.obl_cv: worst difference %.1e' % w2); R.check('library routine (1e-8)', w2 < 1e-8); R.value('largest difference to scipy.special.obl_cv', '%.1e' % w2)
R.end()
