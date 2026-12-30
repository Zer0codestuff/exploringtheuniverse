"""Do real, published, resolved doubles come back as often as the artificial ones? Every GMP / Hubble / MUSE / ERIS / OSIRIS target with two or more points, whatever its class: catalogue shape amplitude, my own amplitude, pair fit, rules.
realdbl.py list | fit k n | sum"""
import sys, os, re; sys.path[:0] = [".", "nodes/dark-matter-not-billion-sun-black-holes"]; import numpy as np, pandas as pd; O = "data/lensing/realdbl/"; os.makedirs(O, exist_ok=True)
import io, time, requests
def adql(q):
    for k in range(25):
        try:
            r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=60)
            if r.status_code == 200 and not r.text.lstrip().startswith("<"): return pd.read_csv(io.StringIO(r.text))
        except requests.RequestException: pass
        time.sleep(4)
    raise RuntimeError("archive")
def rows():
    P = "data/papers/"; R = []
    for f, tag in (("2610.27086", "ERIS"), ("2512.11960", "MUSE"), ("2305.11850", "MUSE24"), ("2305.07396", "LBT"), ("2301.03091", "OSIRIS"), ("2203.11234", "HST22")):
        for m in re.finditer(r"(\d\d):(\d\d):(\d\d\.\d+)\s+([+\-−–])(\d\d):(\d\d):(\d\d\.?\d*)", open(P + f + ".txt").read()): h, a, s, g, d, b, c = m.groups(); R.append((tag, 15 * (int(h) + int(a) / 60 + float(s) / 3600), (1 if g == "+" else -1) * (int(d) + int(b) / 60 + float(c) / 3600)))
    return pd.DataFrame(R, columns=["tag", "ra", "dec"])
if sys.argv[1] == "list":
    from gdr4 import tap; r = rows(); T = []
    h = pd.read_csv("nodes/gaia-dr4-quasar-pairs-hubble-check/data/hubble_gaia_table.csv", dtype={"gaia_source_id": "Int64"}); h = h[(h.hubble_pair == True) & h.gaia_source_id.notna()]; h["gaia_source_id"] = h.gaia_source_id.astype("int64")
    try: import healpy as hp; pix = lambda a, d: hp.ang2pix(4096, a, d, nest=True, lonlat=True)
    except ImportError: from astropy_healpix import HEALPix; import astropy.units as u; H_ = HEALPix(4096, order="nested"); pix = lambda a, d: H_.lonlat_to_healpix(a * u.deg, d * u.deg)
    C = []
    for a in r.itertuples(): e = 1.5 / 3600; c = np.cos(np.radians(a.dec)); C += [int(pix(a.ra + i * e / c, a.dec + j * e)) for i in (-1, 0, 1) for j in (-1, 0, 1)]
    C = sorted(set(C)); w = 2 ** 35
    for i in range(0, len(C), 8): q = " or ".join(f"source_id between {c * w} and {c * w + w - 1}" for c in C[i:i + 8]); T.append(adql(f"select source_id, ra, dec, raw_g_mean_mag as g, ipd_gof_harmonic_amplitude as amp, ipd_frac_multi_peak as fmp from gaiadr4.all_source_astrometry where {q}"))
    T.append(adql("select source_id, ra, dec, raw_g_mean_mag as g, ipd_gof_harmonic_amplitude as amp, ipd_frac_multi_peak as fmp from gaiadr4.all_source_astrometry where source_id in (%s)" % ",".join(map(str, h.gaia_source_id)))); d = pd.concat(T).drop_duplicates("source_id"); d["tag"] = [next((a.tag for a in r.itertuples() if np.hypot((a.ra - x.ra) * np.cos(np.radians(x.dec)), a.dec - x.dec) < 5e-4), "HST25" if x.source_id in set(h.gaia_source_id) else "") for x in d.itertuples()]; d = d[d.tag != ""]; d.to_csv(O + "list.csv", index=False); print(len(r), len(d), d.tag.value_counts().to_dict())
elif sys.argv[1] == "fit":
    import gaia_images as G, inject as I; d = pd.read_csv(O + "list.csv"); k, n = map(int, sys.argv[2:])
    for x in d.iloc[k::n].itertuples():
        f = f"{O}f_{x.source_id}.csv"
        if os.path.exists(f): continue
        try: s = G.read(x.source_id); z = None if s is None else G.Src(s, G.T); g = dict(fail=1) if z is None else dict(fail=0, mine=I.amplitude(z), nt=z.nt, **z.fit(z.th))
        except Exception as e: g = dict(fail=2, why=repr(e)[:80].replace(",", ";"))
        pd.DataFrame([dict(source_id=x.source_id, **g)]).to_csv(f + ".tmp", index=False); os.replace(f + ".tmp", f); print(x.source_id, g, flush=True)
