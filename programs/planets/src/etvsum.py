"""timing amplitude against the dark-companion prediction for a list with source_id, period, period_error, semi_major_axis, parallax, inclination, m, pin"""
import sys; sys.path.insert(0, 'programs/planets/src'); from etvfit import *
c = pd.read_csv(sys.argv[1]); R = []
if 'semi_major_axis' not in c: c = c.rename(columns=dict(a='semi_major_axis', plx='parallax', inc='inclination', P='period', e='eccentricity', S='significance', G='phot_g_mean_mag')); c['period_error'] = .03 * c.period
for r in c.itertuples():
    x = load(r.source_id)
    if x is None: continue
    x = x[~x.src.eq('qlp') | (x.sec < 100)]
    A0 = r.semi_major_axis / r.parallax * AUS * np.sin(np.radians(r.inclination)); q = amp(x, r.period, r.period_error, quad=len(x) > 10); R.append(dict(sid=r.source_id, G=r.phot_g_mean_mag, plx=r.parallax, P=r.period, e=r.eccentricity, inc=r.inclination, sig=r.significance, m=r.m, pin=r.pin, Adark=A0, **q))
R = pd.DataFrame(R); R['ratio'] = R.A / R.Adark; R['ndark'] = (R.A - R.Adark) / R.eA; print(R.round(2).to_string())
