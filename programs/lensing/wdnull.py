"""Goal M: sources WITHOUT a parallax in gaia_source whose single-star solution (all_source_astrometry) puts them within 125 pc and below the main sequence. By source_id ranges (12 base pixels x 4), resumable. wdnull.py k n"""
import sys, os, io, time, requests, pandas as pd; O = "data/lensing/wd/null/"; os.makedirs(O, exist_ok=True); k, n = map(int, sys.argv[1:]); W = 2 ** 59 // 4
def adql(q):
    for i in range(30):
        try:
            r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=170)
            if r.status_code == 200 and not r.text.lstrip().startswith("<"): return pd.read_csv(io.StringIO(r.text))
            if r.status_code == 400: print(r.text[150:700]); raise SystemExit
        except requests.RequestException: pass
        time.sleep(3)
    raise RuntimeError("archive")
for p in range(48)[k::n]:
    f = f"{O}{p}.parquet"
    if os.path.exists(f): continue
    t = time.time(); d = adql(f"select g.source_id, g.ra, g.dec, g.phot_g_mean_mag, g.bp_rp, a.parallax, a.parallax_error, a.pmra, a.pmra_error, a.pmdec, a.pmdec_error, a.ipd_gof_harmonic_amplitude as amp, a.ipd_frac_multi_peak as fmp from gaiadr4.gaia_source as g join gaiadr4.all_source_astrometry as a on g.source_id = a.source_id where g.source_id between {p * W} and {(p + 1) * W - 1} and g.parallax is null and a.parallax > 8 and a.parallax > 5 * a.parallax_error and g.phot_g_mean_mag < 20.9 and g.phot_g_mean_mag + 5 * log10(a.parallax) - 10 > 9"); d.to_parquet(f + ".tmp"); os.replace(f + ".tmp", f); print(p, len(d), round(time.time() - t), flush=True)
