"""Coordinator check of the white dwarf valley with Gaia's own catalogue only (no blind search, no injections of the agent): periods of the published DR4 orbits of the same 8,273
white dwarfs, against the published orbits of ordinary dwarfs of the same brightness and distance, which show how well Gaia sees each separation."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, '.')
from gdr4 import tap
s = pd.read_csv('nodes/white-dwarf-pairs-valley-at-1-au/stars.csv.gz'); C = "source_id, solution_type, parallax, period, eccentricity, semi_major_axis, semi_major_axis_error"; D = []
for part in np.array_split(s.source_id.values, 10): D.append(tap.tap(f"select {C} from gaiadr4.nss_two_body_orbit where source_id in ({','.join(map(str, part))})"))
w = pd.concat(D).assign(k='wd')
d = tap.tap_async(f"select n.source_id, n.solution_type, n.parallax, n.period, n.eccentricity, n.semi_major_axis, n.semi_major_axis_error, g.phot_g_mean_mag as gmag, g.bp_rp from gaiadr4.nss_two_body_orbit n join gaiadr4.gaia_source g on g.source_id = n.source_id where n.parallax > 8 and g.phot_g_mean_mag between 14 and 17.5 and g.bp_rp > 1.8").assign(k='ms')
def prep(x, M): x = x[x.semi_major_axis.notna() & (x.semi_major_axis / x.semi_major_axis_error > 20)].sort_values('solution_type').drop_duplicates('source_id').copy(); x['a'] = (x.period / 365.25) ** (2 / 3) * M ** (1 / 3); x['pull'] = x.semi_major_axis / x.parallax / x.a; return x
w = prep(w, 1.24); d = prep(d[d.gmag + 5 * np.log10(d.parallax / 100) > 9], .5); B = [.1, .2, .35, .6, .85, 1.7, 2.8, 4, 7]
for lab, x in (('white dwarfs', w), ('ordinary dwarfs', d)):
    x = x[x.pull.between(.03, .75)]; n = np.histogram(x.a, B)[0]; print(lab, len(x), dict(zip(['%g-%g' % z for z in zip(B, B[1:])], n)), ' per factor 10:', (n / np.diff(np.log10(B))).round().astype(int), ' e < 0.1 at 0.6 to 2.8:', (x[x.a.between(.6, 2.8)].eccentricity < .1).sum(), 'of', x.a.between(.6, 2.8).sum())
    if lab[0] == 'w': nw = n
    else: r = nw / n * 100; print('white dwarf orbits per 100 ordinary orbits:', r.round(1)); q = lambda i, j: nw[i:j].sum() / n[i:j].sum(); print('inside 0.1-0.6: %.4f, valley 0.85-2.8: %.4f, 2.8-7: %.4f' % (q(0, 3), q(4, 6), q(6, 8)))
