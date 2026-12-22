"""Vetting of a short-period candidate: periodogram peaks in subsets, calibration on/off, floors, orbit in each subset. vet.py sid [sid...]"""
import sys; A = sys.argv[1:]; sys.argv = ['x']; sys.path.insert(0, 'programs/planets/src'); from final import *
def peaks(S, n=4):
    s = S.copy(); o = []
    for _ in range(n): i = s.argmax(); o.append('%.0f d (%.1f)' % (365.25 / F[i], s[i])); s[abs(F - F[i]) < .12] = 0
    return ', '.join(o)
for s in map(int, A):
    L = [pd.read_parquet(O + f, filters=[('sid', '==', s)]) for f in ('tr25f.parquet', 'tr25m.parquet', 'trrv.parquet')]; tr = next(x for x in L if len(x)); r = CAT.loc[s]; full = star(s, tr, r); q = full.orbit(365.25 / F[full.pg()[1][0].argmax()]); print('==', s, 'G %.2f C %.2f plx %.1f M %.2f N %d' % (r.G, r.C, r.plx, r.mass, full.n), 'P %.0f e %.2f a %.0f uas m %.0f ME' % (q['P'], q['e'], 1e3 * q['a'], mass(q['a'], q['plx'], q['P'], r.mass) / ME)); tm = tr.t.median()
    c = 2 * np.pi / (q['P'] / 365.25)
    for nm, st in (('all', full), ('no calib', Star(tr, r.C, r.rv, r.ra, r.dec, cal=None)), ('fov A', star(s, tr[tr.fov == tr.fov.min()], r)), ('fov B', star(s, tr[tr.fov == tr.fov.max()], r)), ('1st half', star(s, tr[tr.t < tm], r)), ('2nd half', star(s, tr[tr.t >= tm], r)), ('after 2016.65', star(s, tr[tr.t > -.85], r)), ('floor 0.06', star(s, tr, r, floor=.06))):
        _, S, c0 = st.pg(); k = np.column_stack([np.cos(c * st.b.t) * np.sin(st.b.th), np.sin(c * st.b.t) * np.sin(st.b.th), np.cos(c * st.b.t) * np.cos(st.b.th), np.sin(c * st.b.t) * np.cos(st.b.th)]); p, C, _, chi = st.fit(extra=k); print('  %-13s N %3d chi2 %.0f -> %.0f circ at P; amps %s; peaks %s' % (nm, st.n, c0[0], chi, (1e3 * p[-4:]).round(0), peaks(S[0])))
    g = tr.groupby(np.floor(tr.t * 365.25 / 1.5)).size(); ph = (tr.t / (q['P'] / 365.25)) % 1; print('  phase coverage (10 bins)', np.histogram(ph, 10, (0, 1))[0], 'sum of parallax-factor correlation: alias of 1 yr with P', round(1 / abs(1 / 365.25 - 1 / q['P'])), 'd')
