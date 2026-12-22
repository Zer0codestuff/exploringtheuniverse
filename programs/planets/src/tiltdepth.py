"""Shallow against deep eclipses: distribution of |i_out - 90| minus that of the controls. If tertiaries are aligned, shallow eclipses (inner orbit further from 90 deg) must move the excess away from 90 deg instead of removing it."""
import sys; sys.path.insert(0, 'programs/planets/src'); from tiltown import *
d, c, own = load(); d = d[(d.ratio >= 200) | d.conf]; d['depth'] = d.derived_primary_ecl_depth.astype(float); A = np.array([0, 5, 10, 15, 20, 25, 30, 40, 50, 90]); H = lambda x: np.histogram(90 - np.degrees(np.arccos(abs(x.ci0))), A)[0]; H = lambda x: np.histogram(np.degrees(np.arcsin(np.clip(abs(x.ci0), 0, 1))), A)[0]
print('own controls' if own else 'catalogue controls', '| columns: |i_out - 90| bins', A)
for r in ((10, 400), (400, 1600), (1600, 1e4)):
    k = H(c[c.ratio.between(*r)]) / len(c[c.ratio.between(*r)])
    for a, b in ((0, .1), (.1, .2), (.2, .4), (.4, 1.5)):
        x = d[d.ratio.between(*r) & d.depth.between(a, b)]; h = H(x); n = h.sum(); m = (h - n * k); print('ratio %5d-%5d depth %.1f-%.1f n %4d' % (*r, a, b, n), 'observed/control', ' '.join('%.2f' % v for v in h / (n * k)), '| err first', '%.2f' % (h[0] ** .5 / (n * k[0])), '| P_in med %.2f' % x.pin.median())
