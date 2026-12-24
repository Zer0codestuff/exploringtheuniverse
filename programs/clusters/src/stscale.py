"""Round 10: DR4 motion errors in each stream field from quasars: factor, its error, and the part common to neighbours (scale of degrees). No stream star is used."""
import sys, os, numpy as np, pandas as pd; sys.path[:0] = ["nodes/star-stream-gd1-calm-sideways", "programs/clusters/src"]; import ststream as S, bulk as B, gd1 as T; from concurrent.futures import ThreadPoolExecutor
C = "source_id ra dec pmra pmdec pmra_error pmdec_error pmra_pmdec_corr parallax parallax_error phot_g_mean_mag bp_rp ruwe astrometric_excess_noise".split(); NAMES = ["Indus", "Jhelum", "C-19", "ATLAS", "Aliqa", "Phoenix"]
def get():
    h = np.unique(np.concatenate([S.table(n).source_id.values.astype("int64") >> 49 for n in NAMES])); print("pixels", len(h)); L = [(f, n) for f, n in B.files("Extra-galactic/QsoCandidates/") if ((h << 49 <= B.region(f)[1]) & (((h + 1) << 49) > B.region(f)[0])).any()]
    def one(z): d = B.table(*z, ["source_id", "classprob_dsc_combmod_quasar"]); return d.source_id.values[(d.classprob_dsc_combmod_quasar > .99).values & np.isin(d.source_id.values >> 49, h)]
    with ThreadPoolExecutor(8) as ex: i = np.concatenate(list(ex.map(one, L)))
    return B.rows("GaiaSource/", i, C)
p = S.O + "qso.parquet"
if not os.path.exists(p): get().to_parquet(p)
q = pd.read_parquet(p); q = q[q.pmra.notna() & (q.ruwe.fillna(9) < 1.4) & ((q.parallax / q.parallax_error).abs() < 5) & (q.astrometric_excess_noise < 5) & q.phot_g_mean_mag.between(16.5, 20)]; print("quasars", len(q)); px = q.source_id.values >> 49
for n in NAMES:
    o = q[np.isin(px, np.unique(S.table(n).source_id.values.astype("int64") >> 49))]; f1, f2, m1, m2, e1, e2, c = S.motion(o, S.rot(n)); G = o.phot_g_mean_mag.values; rng = np.random.default_rng(1); r = []
    for m, e in ((m1, e1), (m2, e2)): b = [T.scale(m[i], e[i])[0] for i in (rng.integers(0, len(m), len(m)) for _ in range(25))]; r.append((*T.scale(m, e), np.std(b)))
    s = [T.scale(m2[w], e2[w])[0] for w in (G < 18.5, (G >= 18.5) & (G < 19.3), G >= 19.3)]; x = np.array(S.u(o.ra.values, o.dec.values)); d = np.degrees(np.arccos(np.clip(x.T @ x, -1, 1))); i, j = np.triu_indices(len(o), 1); d = d[i, j]; ok = (np.abs(m1 / e1) < 4) & (np.abs(m2 / e2) < 4); L = []
    for lo, hi in ((0, .5), (.5, 1), (1, 2), (2, 4), (4, 8)):
        w = (d > lo) & (d < hi) & ok[i] & ok[j]; t = [];
        for m, e in ((m1, e1), (m2, e2)): W = 1 / (e[i[w]] * e[j[w]])**2; t.append(((m[i[w]] * m[j[w]] * W).sum() / W.sum(), W.sum()**-.5))
        L.append("%g-%g deg %+.0f %+.0f +- %.0f" % (lo, hi, t[0][0] * 1e6, t[1][0] * 1e6, t[1][1] * 1e6))
    print("%-8s n %5d | factor along %.3f +- %.3f, across %.3f +- %.3f (bright/middle/faint %.2f %.2f %.2f) | mean %+.4f %+.4f mas/yr | common part (uas/yr)^2: %s" % (n, len(o), r[0][0], r[0][2], r[1][0], r[1][2], *s, r[0][1], r[1][1], "; ".join(L)), flush=True)
