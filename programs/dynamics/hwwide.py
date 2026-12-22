"""Goal E (c): wide companions of heavy against normal white dwarfs. hwwide.py predict | wd | comp | test"""
import sys, os, io, time, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]
D = "data/dynamics/hw/"; SB = np.array([100, 200, 400, 800, 1600, 3200, 6400, 10000]); g = np.random.default_rng(4)
def survive(sig, mu=0., M=1.55, n=1500000):
    """share of companions kept, by projected separation AFTER the kick relative to the number that was there BEFORE in the same bin; log-flat semi-major axis falling as a^-0.5 per dex beyond 500 AU, thermal eccentricity; an impulsive isotropic Maxwellian kick with one-dimensional spread sig [km/s]"""
    a = 10**g.uniform(1, 5, n); w = np.where(a > 500, (a / 500)**-.5, 1.); e = np.sqrt(g.uniform(0, .98, n)); m = g.uniform(0, 2 * np.pi, n); E = m.copy()
    for _ in range(30): E -= (E - e * np.sin(E) - m) / (1 - e * np.cos(E))
    r = a * (1 - e * np.cos(E)); k = np.sqrt(1 - e**2); X = np.c_[a * (np.cos(E) - e), a * k * np.sin(E), 0 * a]; vs = 29.785 * np.sqrt(M / a) / (1 - e * np.cos(E)); V = np.c_[-vs * np.sin(E), vs * k * np.cos(E), 0 * a]; V2 = V + sig * g.standard_normal((n, 3)); en = (V2**2).sum(1) / 2 - 29.785**2 * M / r
    h = np.histogram; u = g.standard_normal((n, 3)); u /= np.linalg.norm(u, axis=1)[:, None]; b = h(np.sqrt(np.maximum(r**2 - (X * u).sum(1)**2, 0)), SB, weights=w)[0]
    ok = en < 0; a2 = -29.785**2 * M / 2 / en[ok]; ev = np.cross(V2[ok], np.cross(X[ok], V2[ok])) / (29.785**2 * M) - X[ok] / r[ok][:, None]; e2 = np.linalg.norm(ev, axis=1).clip(0, .9999); m = g.uniform(0, 2 * np.pi, ok.sum()); E = m.copy()
    for _ in range(40): E -= np.clip((E - e2 * np.sin(E) - m) / (1 - e2 * np.cos(E)), -1, 1)
    r2 = a2 * (1 - e2 * np.cos(E)); c = g.uniform(-1, 1, ok.sum()); return h(r2 * np.sqrt(1 - c**2), SB, weights=w[ok])[0] / b
def predict():
    L = survive(.5, M=1.1); print("bins [AU]", SB.tolist()); print("light, 0.5 km/s in one dimension:", L.round(2).tolist())
    for s in (.5, 1., 2., 2.5, 3.5, 5.): x = survive(s); print(f"heavy, {s} km/s: kept", x.round(3).tolist(), "| ratio heavy/light", (x / L).round(3).tolist())
def wds():
    """white dwarfs of Gentile Fusillo et al. 2021 with parallax > 5 mas, S/N > 20, 6,500 to 30,000 K, 0.55 to 0.70 or 0.95 to 1.2 Msun (H atmosphere)"""
    d = pd.read_parquet(D + "gf21.parquet"); d = d[(d.Plx > 5) & (d.Pwd > .75) & d.TeffH.between(6500, 30000) & (d.Gmag < 20) & (d.MassH.between(.55, .7) | d.MassH.between(.95, 1.2))].copy(); d["heavy"] = d.MassH > .9; d["dec"] = d.DE_ICRS + 1.5 * d.pmDE / 3.6e6; d["ra"] = d.RA_ICRS + 1.5 * d.pmRA / 3.6e6 / np.cos(np.radians(d.DE_ICRS)); d["rad"] = (10000 * d.Plx / 3.6e6).clip(upper=.4); return d.reset_index(drop=True)
def xmatch(d, tag):
    """all DR4 sources with a parallax near that of the white dwarf inside 10,000 AU, by table upload"""
    import requests, re; f = D + f"near_{tag}.parquet"; o = []; B = "https://gea.esac.esa.int/tap-server/tap"
    for k in range(0, len(d), 2500):
        c = D + f"near_{tag}_{k}.parquet"
        if os.path.exists(c): o.append(pd.read_parquet(c)); continue
        u = d.iloc[k:k + 2500][["wid", "ra", "dec", "rad", "Plx"]].rename(columns=dict(ra="wra", dec="wdec", Plx="wplx")); x = "".join(f"<TR>{''.join(f'<TD>{v}</TD>' for v in r)}</TR>" for r in u.itertuples(index=False)); fl = "".join(f'<FIELD name="{n}" datatype="{"int" if n == "wid" else "double"}"/>' for n in u.columns)
        vot = f'<?xml version="1.0"?><VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE><TABLE name="w">{fl}<DATA><TABLEDATA>{x}</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>'
        q = "select w.wid, distance(point(w.wra, w.wdec), point(g.ra, g.dec)) * 3600 as sep, g.source_id, g.ra, g.dec, g.parallax, g.parallax_error, g.pmra, g.pmra_error, g.pmdec, g.pmdec_error, g.phot_g_mean_mag, g.bp_rp, g.ruwe from tap_upload.w as w join gaiadr4.gaia_source as g on 1 = contains(point(g.ra, g.dec), circle(w.wra, w.wdec, w.rad)) where g.parallax > 0.75 * w.wplx and g.parallax < 1.33 * w.wplx"
        for t in range(5):
            try:
                r = requests.post(B + "/async", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", PHASE="RUN", MAXREC="3000000", QUERY=q, UPLOAD="w,param:w"), files=dict(w=("w.vot", vot, "application/x-votable+xml")), timeout=120, allow_redirects=False); url = r.headers["location"]; t0 = time.time()
                while time.time() - t0 < 1500:
                    time.sleep(4); ph = requests.get(url + "/phase", timeout=60).text.strip()
                    if ph in ("COMPLETED", "ERROR", "ABORTED"): break
                if ph != "COMPLETED": raise RuntimeError(ph + re.sub("<[^>]+>", " ", requests.get(url + "/error", timeout=60).text)[:300])
                z = pd.read_csv(io.StringIO(requests.get(url + "/results/result", timeout=300).text)); z.to_parquet(c); o.append(z); print(tag, k, len(z), "%.0fs" % (time.time() - t0), flush=True); break
            except Exception as e: print("retry", repr(e)[:300], flush=True); time.sleep(20)
        else: raise SystemExit("archive")
    pd.concat(o).to_parquet(f)
def comp():
    d = wds(); d["wid"] = np.arange(len(d)); d.to_parquet(D + "wd_sample.parquet"); print("white dwarfs", d.heavy.value_counts().to_dict(), flush=True); xmatch(d, "real")
    for j, s in enumerate((.6, -.6)): x = d.copy(); x["dec"] = x.dec + np.where(np.abs(x.dec + s) < 89, s, -s); xmatch(x, f"shift{j}")
if __name__ == "__main__": {"predict": predict, "comp": comp}[sys.argv[1]]()
