"""Rule 7: stars whose published orbit is not seen in velocity: is there a slow drift (line + parabola)? A piece of a longer orbit leaves one, a false orbit does not. F test, share with p < 0.01 (1% by chance)."""
import numpy as np, pandas as pd, sys; sys.path.insert(0, 'programs/planets/src'); from orbrep import *; from scipy.stats import f as Fd
w['r'] = (w.chi0 * (w.nv - 1) - w.drift).clip(lower=1e-9) / (w.nv - 3); w['pd'] = Fd.sf(w.drift / 2 / w.r, 2, w.nv - 3); w['vd'] = np.sqrt((w.drift - 2 * w.r).clip(lower=0) / w.A / w.f) * w.K   # drift size in units of the predicted curve, as km/s
c = w[(w.cls != 'SB1') & (w.nv >= 12) & (w.f < 9) & (w.es > 3) & w.m2.between(5, 80)]; Y = c.period.between(330, 400) & (c.sig < 10)
def out(lab, u): print('%-58s n %4d  drift p < 0.01: %5.1f%%  p < 1e-4: %5.1f%%' % (lab, len(u), 100 * (u.pd < .01).mean(), 100 * (u.pd < 1e-4).mean())) if len(u) > 4 else None
for one_ in ('no such motion', 'as predicted'):
    u = c[c.one == one_]; print(one_.upper())
    out('one-year window, sig < 10', u[Y]); out('P < 100 d, sig < 10', u[(u.period < 100) & (u.sig < 10)]); out('P 100 to 300 d, sig < 10', u[u.period.between(100, 300) & (u.sig < 10)]); out('P 400 to 1000 d', u[u.period.between(400, 1000)]); out('P 1000 to 1500 d', u[u.period.between(1000, 1500)]); out('P 1500 to 2000 d', u[u.period.between(1500, 2000)]); out('P > 2000 d', u[u.period > 2000])
# control: stars with no expected signal in any class (es < 0.7), same number of transits
k = w[(w.es < .7) & (w.nv >= 12) & (w.f < 9) & (w.cls != 'SB1') & (w.period < 1000)]; out('CONTROL: weak predicted signal, P < 1000 d', k)
