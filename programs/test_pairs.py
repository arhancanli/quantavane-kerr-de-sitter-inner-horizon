"""Size of all components of the difference U - C at pairs of points (r, r'), r != r' included, for many (l, m, w); usage: test_pairs.py 1|2 [lmax]
Expected: bounded uniformly down to r - r1 = 1e-12 and decreasing in l; the (v,v) component tends to the number e for r, r' -> r1."""
import sys, time
from multiprocessing import Pool
from core import *
from report import Report
HOLES = {'1': ('.5', '1', '3', '0.6666666666666666666667', '.45'), '2': ('.6', '1', '1.8', '1', '.55')}
EPS = ('0.1', '0.05', '0.02', '1e-2', '1e-3', '1e-5', '1e-8', '1e-12')
h = Quartic(*HOLES[sys.argv[1]][:4]); wall = arb(HOLES[sys.argv[1]][4]); lmax = int(sys.argv[2]) if len(sys.argv) > 2 else 30
def sups(o, G):
    """largest |component| over v, u at pairs with: r = r'; r != r'; both r - r1 <= 1e-5; [3] the identity in one or two places, divided by 1+|r_*|; [4] both r - r1 >= 1e-3"""
    p = [o.at(e) for e in EPS]; s = [0.]*5
    for i, a in enumerate(p):
        for k, b in enumerate(p):
            c = max(num(form(G, a[x], b[y])) for x in 'uv' for y in 'uv'); j = 0 if i == k else 1; s[j] = max(s[j], c)
            if min(i, k) >= 5: s[2] = max(s[2], c)
            if max(i, k) <= 4: s[4] = max(s[4], c)
            s[3] = max(s[3], num(form(G, a['o'], b['o'])), *(num(form(G, a['o'], b[y])) for y in 'uv'))
    return s, abs(float(form(G, p[-1]['v'], p[-1]['v']).real*h.A['m'])-o.e)
def frequencies(m):
    g = [1e-6, -1e-6, .01, -.01, .06, -.06, .2, -.2, .6, -.6, 1.5, -1.5]; d2 = m*(h.f['p']-h.f['m']); d3 = m*(h.f['c']-h.f['m'])
    if m: g += [d2+1e-6, d2-1e-6, d2+.04, d2-.04, d3+1e-6, d3-1e-6, d3+.04, d3-.04, (d2+d3)/2, .8*d2+.2*d3, .2*d2+.8*d3]
    return g
def one(t):
    l, m, w1 = t; o = Mode(h, l, m, w1, wall); s, lim = sups(o, o.G[0]); n, _ = sups(o, o.G[1])
    return l, m, w1, o.tau, o.err, o.e, s, lim, max(n[:2]), o.terms
if __name__ == '__main__':
    R = Report(); T = time.time(); ls = [l for l in (0, 1, 2, 3, 4, 6, 8, 11, 14, 18, 24, 30) if l <= lmax]
    jobs = [(l, m, w) for l in ls for m in sorted({0, 1, 2, l//2, l-1, l} & set(range(l+1))) for w in frequencies(m)]
    print('hole', HOLES[sys.argv[1]], 'A %.5f L %.5f Omega %.4f %.4f %.4f kappa %.4f %.4f %.4f' % (float(h.a), float(h.lam), *h.f.values(), *(float(h.kap[j]) for j in NAMES)), len(jobs), 'modes', flush=True)
    with Pool() as P: res = P.map(one, jobs, chunksize=4)
    S = {}
    for l in ls:
        q = [x for x in res if x[0] == l]; b = max(q, key=lambda x: max(x[6][:2])); opp = [x for x in q if x[3] < 0]
        S[l] = [max(x[6][j] for x in q) for j in range(5)]+[max(x[8] for x in q)]
        print('l %2d  r=r\' %.2e  r!=r\' %.2e (m %d, w1 %.3g)  both close %.2e  with identity %.2e  other wall %.2e  tau<0 only %.2e (%d)  max|e| %.2e' % (
            l, S[l][0], S[l][1], b[1], b[2], S[l][2], S[l][3], S[l][5], max([max(x[6][:2]) for x in opp] or [0]), len(opp), max(abs(x[5]) for x in q)), flush=True)
    top = [max(S[l][:2]) for l in ls]; big = max(top); L = ls[-1]; half = [l for l in ls if l >= 6]
    slope = np.polyfit(half, [np.log(max(S[l][:2])/(1+l)**2) for l in half], 1)[0]; slope3 = np.polyfit(half, [np.log(S[l][3]) for l in half], 1)[0]
    print('fitted factor per unit of l, l >= 6: %.3f (derivatives, after division by (1+l)^2), %.3f (with identity)' % (np.exp(slope), np.exp(slope3)))
    neg = sum(x[3] < 0 for x in res); q = max(res, key=lambda x: x[4])
    print('energy relations: worst %.0e at l %d m %d w1 %.4g; longest series %d terms' % (q[4], q[0], q[1], q[2], max(x[9] for x in res)))
    R.check('energy relations of the connection coefficients, worst %.0e' % max(x[4] for x in res), max(x[4] for x in res) < 1e-25)
    R.check('modes with tau < 0 included: %d' % neg, neg > 50)
    R.check('wall inside the region where the one-sided energy is positive', wall_ok(h, wall))
    R.check('derivative components decrease with l (factor < 0.95)', np.exp(slope) < .95)
    R.check('components with the identity / (1+|r_*|) decrease with l (factor < 0.95)', np.exp(slope3) < .95)
    R.check('value at l = %d below 1/3 of the largest' % L, top[-1] < big/3)
    R.check('no growth for r, r\' -> r1', all(S[l][2] <= 3*S[l][4] for l in ls))
    R.check('(v,v) component at 1e-12 equals e, worst error/largest %.1e' % (max(x[7] for x in res)/big), max(x[7] for x in res) < 1e-3*big)
    R.check('second boundary condition at the wall: also decreasing', S[L][5] < max(S[l][5] for l in ls)/3)
    l, m, w = 8, 2, .01; o = Mode(h, l, m, w, wall); good = max(sups(o, o.G[0])[0][:2])
    for name, k in (('phase of the continued solution off by 1e-3', dict(phase=1e-3)), ('kappa_1 off by 1e-3 in the weights of C', dict(tfac=1.001))):
        o = Mode(h, l, m, w, wall, **k); v = max(sups(o, o.G[0])[0][:2]); print('   l=8 m=2 w1=.01: correct %.2e, %s: %.2e' % (good, name, v)); R.control(name, v > 10*good)
    print('time %.0f s' % (time.time()-T)); R.end()
