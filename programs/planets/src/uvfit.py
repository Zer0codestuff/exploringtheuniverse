"""each HEAVY hit: which white dwarf of mass m2 gives the light? T from FUV (or from the NUV excess), then the NUV it should give and its share of G"""
import sys; sys.argv = ['x', 'quiet']
try: exec(open('programs/planets/src/uvtest.py').read())
except SystemExit: pass
print('grid keys', list(G0), list(P)); e = Q[Q.nuv.notna()]; y = e.nuv - e.G; med = [np.median(y[(e.c - x).abs() < .15]) if ((e.c - x).abs() < .15).sum() >= 8 else np.nan for x in B]; hostN = lambda c: np.interp(c, B[np.isfinite(med)], np.array(med)[np.isfinite(med)])
hh = pd.read_csv('programs/planets/out/uvhits_heavy.csv').sort_values('m2'); g = pd.read_csv('nodes/light-test-dark-companions-dr4/gams_light.csv.gz', low_memory=False).set_index('source_id'); R = []
for r in hh.itertuples():
    for A in sorted({0., max(np.nan_to_num(r.azero_gspphot), 0)}):
        m = min(r.m2, 1.36); k = P if m > 1.05 else G0; T = np.linspace(3.75, 4.76, 800); o = {b: k[b](np.column_stack([np.full(800, m), T])) + (5 * np.log10(100 / r.parallax) + a * A if b != 'age' else 0) for b, a in (('FUV', 2.5), ('NUV', 2.4), ('G', .85), ('age', 0))}
        host = r.G + hostN(r.c); xs = 10 ** (-.4 * r.nuv) - 10 ** (-.4 * host); nx = -2.5 * np.log10(xs) if xs > 0 else 99
        tgt, b = (r.fuv, 'FUV') if np.isfinite(r.fuv) else (nx, 'NUV'); d = np.abs(np.nan_to_num(o[b], nan=99) - tgt); i = d.argmin(); R.append((r.source_id, round(r.m1, 2), round(r.m2, 2), round(r.eccentricity, 2), round(r.period), round(r.c, 2), g.mh_gspphot.get(r.source_id), A, round(host, 2), r.nuv, round(nx, 2), r.fuv, round(r.eF, 2), b, round(d[i], 2), int(10 ** T[i]), round(o['NUV'][i], 2), round(o['G'][i] - r.G, 1), round(10 ** o['age'][i] / 1e9, 2)))
print(pd.DataFrame(R, columns='id m1 m2 e P c mh A0 hostN nuv excN fuv eF by miss T wdN dG age'.split()).to_string())
