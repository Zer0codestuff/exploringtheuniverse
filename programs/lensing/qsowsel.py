"""Frozen selection from the wide table (LOG.md 23 Dec) and size of its parent sample. usage: qsowsel.py parent | select"""
import sys; sys.path.insert(0, "."); import numpy as np, pandas as pd, io, requests; from gdr4.tap import tap, tap_async; from astropy.coordinates import SkyCoord; import astropy.units as u
Q = "data/lensing/qso/"
def sky(d):
    c = SkyCoord(d.ra.values * u.deg, d.dec.values * u.deg); return (np.abs(c.galactic.b.deg) > 25) & (c.separation(SkyCoord(80.9 * u.deg, -69.75 * u.deg)).deg > 10) & (c.separation(SkyCoord(13.2 * u.deg, -72.8 * u.deg)).deg > 5)
def wise(d, R=1.5):      # CatWISE 2020 from IRSA, table upload
    O = []
    for i in range(0, len(d), 4000):
        t = d.iloc[i:i + 4000][["source_id", "ra", "dec"]]; f = io.StringIO(); f.write("|   source_id          |      ra      |      dec     |\n|   char               |    double    |    double    |\n"); [f.write(f" {s:<22d} {a:14.8f} {b:14.8f} \n") for s, a, b in t.itertuples(index=False)]
        for k in range(4):
            try:
                r = requests.post("https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query", data=dict(catalog="catwise_2020", spatial="Upload", uradius=R, outfmt=1, selcols="w1mpro,w2mpro,w1snr,w2snr"), files=dict(filename=("t.tbl", f.getvalue())), timeout=900); L = r.text.splitlines(); h = [x for x in L if x.startswith("|")][0]; b = [j for j, x in enumerate(h) if x == "|"]; n = [h[p + 1:q].strip() for p, q in zip(b[:-1], b[1:])]; O.append(pd.DataFrame([[x[p:q].strip() for p, q in zip(b[:-1], b[1:])] for x in L if not x.startswith(("|", "\\"))], columns=n)); break
            except Exception as e: print("wise", i, str(e)[:100], L[:3] if "L" in dir() else "", flush=True)
    w = pd.concat(O); k = [c for c in w if c.startswith("source_id")][0]; w = w.rename(columns={k: "source_id"}); w["source_id"] = w.source_id.astype("int64")
    for c in ("w1mpro", "w2mpro", "dist_x"): w[c] = pd.to_numeric(w[c], errors="coerce")
    return w.sort_values("dist_x").drop_duplicates("source_id")[["source_id", "w1mpro", "w2mpro", "dist_x"]]
S = pd.read_parquet(Q + "S.parquet", columns=["source_id"])
if sys.argv[1] == "parent":
    D = []
    for j in ([int(x) for x in sys.argv[2].split(',')] if len(sys.argv) > 2 else range(12)):      # random slices of 3 million sources each
        for t in range(3):
            try: D.append(tap_async(f"select g.source_id, g.ra, g.dec, g.phot_g_mean_mag as gm, g.parallax, g.parallax_error, g.pmra, g.pmdec, q.classprob_dsc_combmod_quasar as pq, q.redshift_qsoc as zq, q.zscore_qsoc from gaiadr4.gaia_source g join gaiadr4.qso_candidates q on q.source_id=g.source_id where g.random_index between {j * 3000000} and {j * 3000000 + 2999999} and g.phot_g_mean_mag between 16 and 20 and q.classprob_dsc_combmod_quasar>0.9", verbose=False)); print("slice", j, len(D[-1]), flush=True); break
            except Exception as e: print("slice", j, str(e)[:60], flush=True)
    d = pd.concat(D); n = tap("select max(random_index) as m from gaiadr4.gaia_source").m[0]; d = d[sky(d)]; d.to_parquet(Q + "parent1.parquet"); print("rows", len(d), "of", n); d["s"] = d.source_id.isin(S.source_id); d = d[(d.parallax < 4 * d.parallax_error) & (np.hypot(d.pmra, d.pmdec) < 3)]; w = wise(d); d = d.merge(w, on="source_id", how="left"); k = (d.w1mpro - d.w2mpro > .6) & (d.gm - d.w1mpro).between(2.4, 5.1); f = n / (3000000 * len(D)); print("scale", f, "candidates", len(d) * f, "with infrared", k.sum() * f, "not in S", (k & ~d.s).sum() * f, "with z>0.8", (k & ~d.s & (d.zq > .8)).sum() * f, "S members", d.s.sum() * f, "infrared passes in S", k[d.s].mean()); print("G hist not in S", np.histogram(d.gm[k & ~d.s], [16, 18, 18.5, 19, 19.5, 20])[0] * f)
else:
    d = pd.read_parquet(Q + "wide.parquet"); print("table", len(d)); d = d[~d.source_id.isin(S.source_id) & d.raw_g_mean_mag.between(16, 20) & (d.ipd_gof_harmonic_amplitude > .5)]; print("G, amplitude, not in S", len(d)); d = d[sky(d)]; print("sky", len(d)); d = d[(d.parallax < 4 * d.parallax_error) & (np.hypot(d.pmra, d.pmdec) < 3)]; print("parallax, motion", len(d)); w = wise(d); d = d.merge(w, on="source_id", how="left"); d.to_parquet(Q + "wsel0.parquet"); print("CatWISE counterpart", d.w1mpro.notna().sum()); d = d[d.w1mpro - d.w2mpro > .6]; print("W1-W2 > 0.6", len(d)); d.to_parquet(Q + "wsel.parquet"); d.assign(kind="W")[["source_id", "kind"]].to_csv(Q + "list4.csv", index=False); print(d[["source_id", "ra", "dec", "raw_g_mean_mag", "ruwe", "ipd_gof_harmonic_amplitude", "ipd_frac_multi_peak", "classprob_dsc_combmod_quasar", "redshift_qsoc", "w1mpro", "w2mpro"]].round(3).to_string()[:9000])
