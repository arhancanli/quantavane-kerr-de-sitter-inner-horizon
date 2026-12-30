"""l = m = 0 for vanishing mass term: w^2 times the undifferentiated component tends to a known constant, the differentiated ones stay bounded.
Also: angular eigenvalues and eigenfunctions against a second discretisation."""
from core import *
from report import Report
R = Report()
def second(h, l, m, w, n=30):
    """Galerkin matrix by Gauss quadrature (no use of the recursion for multiplication by x); basis s^|m| P_k(x)"""
    x, g = np.polynomial.legendre.leggauss(90); s2 = 1-x*x; a, lam, Xi, mu2 = float(h.a), float(h.lam), float(h.Xi), float(h.mu2); M = abs(m); I = np.eye(n)
    f = s2**(M/2.); P = np.array([np.polynomial.legendre.legval(x, I[k])*np.sqrt(k+.5) for k in range(n)]); F = P*f
    dF = np.array([f*np.polynomial.legendre.legval(x, np.polynomial.legendre.legder(I[k]))*np.sqrt(k+.5) for k in range(n)])-M*x/s2*F
    Dt = 1+lam*a*a*x*x; K = (dF*(g*s2*Dt))@dF.T+(F*(g*(Xi**2*(m-a*w*s2)**2/(Dt*s2)+mu2*a*a*x*x)))@F.T; N = (F*g)@F.T
    C = np.linalg.inv(np.linalg.cholesky(N)); return np.linalg.eigvalsh(C@K@C.T)[l-M]
h = Quartic('.5', '1', '3', '0.6666666666666666666667'); x, g = np.polynomial.legendre.leggauss(60); worst = norm = 0.
for l, m, w in ((0, 0, .3), (2, 1, 1.1), (3, 2, -2.), (6, 2, 3.), (5, 0, 5.)):
    E, s = angular(h, l, m, w, tuple(x[:30])); worst = max(worst, abs(E/second(h, l, m, w)-1)); norm = max(norm, abs(2*np.dot(g[:30], s)-1))
R.check('angular eigenvalues, two discretisations, relative difference %.0e' % worst, worst < 1e-8); R.check('normalisation of the eigenfunctions, error %.0e' % norm, norm < 1e-9)
R.control('eigenvalue of -w in place of w', abs(second(h, 2, 1, -1.1)/angular(h, 2, 1, 1.1)[0]-1) > 1e-3)
for r in (('.5', '1', '3', '.45'), ('.6', '1', '1.8', '.55')):
    z = Quartic(*r[:3], '0'); A, C = float(z.A['p']), float(z.A['c']); pred = 4*(float(z.kap['p'])*A+float(z.kap['c'])*C)/(np.pi*(A+C)**2); lg = 1+abs(np.log(.05))/(2*float(z.kap['m'])); out = []
    for w in (1e-3, 1e-4, 1e-5):
        o = Mode(z, 0, 0, w, arb(r[3])); p = o.at('0.05'); c = lambda i: float(form(o.G[0], p[i], p[i]).real); out.append((w*w*c('o')*lg**2, c('v'), c('u'), o.e))
        print('w %.0e  w^2 (1,1) %.7f  predicted %.7f  (v,v) %.6e  (u,u) %.6e  e %.6e' % (w, out[-1][0], pred, *out[-1][1:]), flush=True)
    R.check('w^2 (1,1) component against the closed formula, relative error %.1e' % abs(out[-1][0]/pred-1), abs(out[-1][0]/pred-1) < 1e-3)
    R.check('(v,v), (u,u) and e converge for w -> 0', all(abs(out[2][i]-out[1][i]) < 1e-2*abs(out[2][i])+1e-9 for i in (1, 2, 3)))
    R.control('formula with the two kappa exchanged', abs(4*(float(z.kap['c'])*A+float(z.kap['p'])*C)/(np.pi*(A+C)**2)/pred-1) > 1e-2)
R.end()
