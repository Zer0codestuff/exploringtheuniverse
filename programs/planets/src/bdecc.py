"""Goal B1 (a): eccentricity and metallicity in the published mass groups, all orbits and clean ones; is there a second change at 42 M_J (Ma and Ge 2014)? Orbits with sig > 10 (noise bias of e below 0.02 there, orbbias.py)."""
import sys; sys.path.insert(0, 'programs/planets/src'); from bdstep import *; from scipy.stats import ks_2samp
i = pd.read_parquet('programs/planets/out/orbbias.parquet'); i = i[~i.null & (i.S > 22) & i.lam.notna() & i.Pf.between(300, 3000) & (abs(np.log(i.Pf / i.P)) < .2)]; i['sg'] = i.af / i.sa
for a, b in ((5, 10), (10, 20), (20, 1e9)): k = i[i.sg.between(a, b)]; print('injections sig %g to %g: mean e fitted - true %.3f (n %d); by true e < .3, .3 to .6, > .6: %s' % (a, b, (k.ef - k.e).mean(), len(k), [(round((q.ef - q.e).mean(), 3)) for q in (k[k.e < .3], k[k.e.between(.3, .6)], k[k.e > .6])]))
s = u[(u.strict_sample == True)]; E = [4, 10, 15, 23, 32, 42, 60, 80, 120]
for lab, v in (('all published', s), ('clean', s[~s.bad]), ('clean, sig > 10', s[~s.bad & (s.sig > 10)])):
    k = pd.cut(v.m2_dark, E); print(lab); print(pd.DataFrame(dict(n=v.groupby(k).size(), e=v.groupby(k).eccentricity.mean().round(3), e_err=v.groupby(k).eccentricity.sem().round(3), mh=v.groupby(k).mh.mean().round(3), mh_err=v.groupby(k).mh.sem().round(3))).T.to_string())
v = s[~s.bad & (s.sig > 10)]
for x, y, z in ((15, 23.1, 40), (23.1, 42, 80), (4, 10, 23.1)):
    p1, p2 = v[v.m2_dark.between(x, y)], v[v.m2_dark.between(y, z)]; print('%g to %g against %g to %g: e %.3f and %.3f, KS p %.3g; [M/H] %.3f and %.3f, KS p %.3g' % (x, y, y, z, p1.eccentricity.mean(), p2.eccentricity.mean(), ks_2samp(p1.eccentricity, p2.eccentricity).pvalue, p1.mh.mean(), p2.mh.mean(), ks_2samp(p1.mh.dropna(), p2.mh.dropna()).pvalue))
