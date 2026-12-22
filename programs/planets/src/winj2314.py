"""Deep window test of one target: bootstrap over visits, rotated-track null, injections of an equal and an unequal pair, orbit uncertainty. usage: winj2314.py <group> <source_id>"""
import sys; SID = int(sys.argv[2]); sys.argv = ['x', 'fit', sys.argv[1]]; sys.path.insert(0, 'programs/planets/src'); import runpy; W_ = runpy.run_path('programs/planets/src/winlight.py', run_name='w'); globals().update({k: v for k, v in W_.items() if not k.startswith('__')})
rw = L[L.source_id == SID].iloc[0]; o = track(SID, rw.P, rw.M); v = V[SID]; a = slope(v, o); rng = np.random.default_rng(0); print('orbit', {k: np.round(o[k], 3) for k in ('P', 'e', 'sep', 'a', 'chi', 'S', 'n')}, 'S/N per window', round(float(np.median(Z['A'][IX[SID]]) / np.sqrt(np.median((Z['v'][IX[SID]] * (Z['v'][IX[SID]] < 1e11)).sum(1)))), 1)); print('f(1-f) = %.3f +- %.3f, transits %d' % (a[0], a[1], a[4]))
vis = np.r_[0, np.cumsum(np.diff(v.t.values) * 365.25 > 1.)]; u = np.unique(vis); bs = []
for _ in range(1000):
    k = np.concatenate([np.where(vis == z)[0] for z in rng.choice(u, len(u))]); bs.append(slope(v.iloc[k], o)[0])
print('visits', len(u), 'bootstrap 2.5 16 50 84 97.5 99.5 %', np.nanpercentile(bs, [2.5, 16, 50, 84, 97.5, 99.5]).round(3))
def rot(o, deg): c, s = np.cos(np.radians(deg)), np.sin(np.radians(deg)); A, B, F_, G = o['ti']; q = dict(o); q['ti'] = np.array([A * c - B * s, A * s + B * c, F_ * c - G * s, F_ * s + G * c]); return q
print('same track rotated by 30 to 150 deg:', [round(slope(v, rot(o, d))[0], 3) for d in range(30, 180, 30)])
z = np.array([slope(V[x], o)[0] for x in sorted(RF, key=lambda z: abs(np.log(G_[z] / G_[SID])))[:60]]); z = z[np.isfinite(z)]; print('60 references of similar flux on this track: median %.3f, 68%% half width %.3f, 95%% range %.3f to %.3f, max %.3f' % (np.median(z), (np.quantile(z, .84) - np.quantile(z, .16)) / 2, *np.quantile(z, [.025, .975]), z.max()))
i = IX[SID]; E, N_ = pos(o, Z['t'][i]); off = E * np.sin(Z['th'][i]) + N_ * np.cos(Z['th'][i])
for f in (.05, .1, .2, .3, .5): print('second star of light fraction %.2f put in (true f(1-f) %.3f): recovered %.3f' % (f, f * (1 - f), slope(visits(i, (f, off)), o)[0] - a[0]))
nr = sorted(RF, key=lambda z: abs(np.log(G_[z] / G_[SID])))[:20]; R_ = []
for s in nr:
    j = IX[s]; E, N_ = pos(o, Z['t'][j]); of = E * np.sin(Z['th'][j]) + N_ * np.cos(Z['th'][j]); R_.append(slope(visits(j, (.3, of)), o)[0])
print('30%% second star (f(1-f) 0.21) put into 20 references: measured median %.3f, min %.3f, 16%% %.3f' % (np.nanmedian(R_), np.nanmin(R_), np.nanquantile(R_, .16)))
r = g.loc[SID]; b = T[T.sid == SID].drop_duplicates('tid').reset_index(drop=True)
for f in (0, 1): print(' telescope', f + 1, 'f(1-f) %.3f +- %.3f' % slope(v[v.fov == f + 1], o)[:2])
for P in (rw.P * .93, rw.P * 1.07): q = track(SID, P, rw.M); print(' start period %.0f -> %.0f, f(1-f) %.3f' % (P, q['P'], slope(v, q)[0]))
