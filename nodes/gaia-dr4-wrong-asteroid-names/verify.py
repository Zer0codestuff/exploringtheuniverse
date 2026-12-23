"""Do 381 asteroid names in Gaia DR4 belong to other bodies? Check from public data only: Gaia archive (positions) and JPL Horizons (where each body was, seen from Gaia).
Reads the claims in wrong_names.csv and moon_transits.csv and tests each one again: place, speed inside the transit and brightness, for the named object and for the body claimed instead;
the same test on names that are not in the table (control). Shares no code with the search. Needs numpy, pandas, requests. About 25 minutes with an empty cache."""
import os, sys, io, json, time, hashlib
import numpy as np, pandas as pd, requests
from concurrent.futures import ThreadPoolExecutor
H = os.path.dirname(os.path.abspath(__file__)) + "/"; K = H + "cache/"; os.makedirs(K, exist_ok=True)
def cached(key, f):
    p = K + hashlib.md5(key.encode()).hexdigest() + ".txt"
    if not os.path.exists(p):
        for i in range(8):
            try: t = f(); break
            except Exception as e: err = e; time.sleep(5 * (i + 1))
        else: raise err
        open(p, "w").write(t)
    return open(p).read()
def tap(q):
    def f():
        r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=600); r.raise_for_status()
        if r.text.lstrip().startswith("<"): raise RuntimeError(r.text[:300])
        return r.text
    return pd.read_csv(io.StringIO(cached(q, f)))
def jpl(cmd, tcb):
    """RA, Dec (deg), motion in RA*cos(Dec) and Dec (arcsec/h), V. tcb: Julian dates TCB."""
    tcb = np.atleast_1d(tcb); tdb = tcb - 1.550505e-8 * (tcb - 2443144.5)
    def f():
        r = requests.get("https://ssd.jpl.nasa.gov/api/horizons.api", params=dict(format="text", COMMAND=f"'{cmd}'", OBJ_DATA="'NO'", EPHEM_TYPE="'OBSERVER'", CENTER="'500@-139479'",
            TLIST=" ".join(f"'{x:.7f}'" for x in tdb), QUANTITIES="'1,3,9'", ANG_FORMAT="'DEG'", CSV_FORMAT="'YES'", TIME_TYPE="'TT'", EXTRA_PREC="'YES'"), timeout=120); r.raise_for_status()
        if "$$SOE" not in r.text and "No matches" not in r.text and "No ephemeris" not in r.text: raise RuntimeError(r.text[-300:])
        return r.text
    t = cached(cmd + " ".join(f"{x:.7f}" for x in tdb), f)
    if "$$SOE" not in t: return np.full((len(tcb), 5), np.nan)
    o = []
    for l in t.split("$$SOE")[1].split("$$EOE")[0].strip().split("\n"):
        o.append([float(x) if x.strip() not in ("n.a.", "") else np.nan for x in l.split(",")[3:8]])
    return np.array(o)
def command(b):
    if b.startswith("("): return b[1:b.index(")")] + ";"
    return f"DES={b};"
def sep(ra, dec, a, d): return np.hypot((a - ra) * np.cos(np.radians(dec)), d - dec) * 3600
def transits(ids):
    o = pd.concat([tap(f"select source_id,transit_id,epoch,ra,dec,position_angle_scan as pa,g_mag from gaiadr4.sso_observation where source_id in ({','.join(map(str, ids[i:i+25]))}) and ra is not null") for i in range(0, len(ids), 25)])
    R = []
    for (s, t), g in o.sort_values("epoch").groupby(["source_id", "transit_id"]):
        x = (g.epoch - g.epoch.mean()).values * 86400; pa = np.radians(g.pa.mean()); al = ((g.ra - g.ra.mean()) * np.cos(np.radians(g.dec.mean())) * np.sin(pa) + (g.dec - g.dec.mean()) * np.cos(pa)).values * 3600
        v = e = np.nan
        if len(g) > 2: v, c = np.polyfit(x, al, 1); e = max(np.sqrt(((al - v * x - c) ** 2).sum() / (len(g) - 2)), .002) / np.sqrt((x ** 2).sum()) * 3600; v *= 3600
        R.append((s, t, 2455197.5 + g.epoch.mean(), g.ra.mean(), g.dec.mean(), pa, v, e, g.g_mag.mean(), len(g)))
    return pd.DataFrame(R, columns="source_id transit_id t ra dec pa v ev G n".split())
def compare(tr, cmd):
    """all transits (at most 6) against one body: largest place difference, does the speed fit, V - G"""
    k = tr.iloc[sorted(set(np.linspace(0, len(tr) - 1, min(len(tr), 6)).astype(int)))]; h = jpl(cmd, k.t.values); s = sep(k.ra.values, k.dec.values, h[:, 0], h[:, 1]); al = h[:, 2] * np.sin(k.pa.values) + h[:, 3] * np.cos(k.pa.values)
    i = k.ev.fillna(1e9).values.argmin(); d = abs(al[i] - k.v.values[i]); dg = h[:, 4] - k.G.values
    return s[0], s.max(), (d < max(1.5, 4 * k.ev.values[i])) if d == d else None, np.nanmedian(dg) if np.isfinite(dg).any() else np.nan
def main():
    w = pd.read_csv(H + "wrong_names.csv", dtype=dict(right_body_dr4_source=str)); m = pd.read_csv(H + "moon_transits.csv")
    c = tap("select count(*) as n from gaiadr4.sso_source where type=3 and number_mp<=0").n[0]; print("unnumbered asteroid names in DR4:", c, "; names claimed wrong:", len(w), w.kind.value_counts().to_dict())
    q = ",".join(map(str, w.source_id)); s = pd.concat([tap(f"select source_id,denomination,n_observations,n_spectra,taxonomic_class,n_observations_fit from gaiadr4.sso_source where source_id in ({','.join(map(str, w.source_id[i:i+200]))})") for i in range(0, len(w), 200)]).set_index("source_id")
    assert (s.denomination.reindex(w.source_id).str.upper().values == w.name_in_dr4.values).all(), "name differs"; print("observations under these names:", s.n_observations.sum(), "; with an orbit in DR4:", (s.n_observations_fit > 0).sum(), "; with a taxonomic class:", s.taxonomic_class.notna().sum())
    tr = transits(w.source_id.tolist()); T = {k: g.sort_values("t") for k, g in tr.groupby("source_id")}; print("transits:", len(tr))
    with ThreadPoolExecutor(2) as e: N = list(e.map(lambda x: compare(T[x.source_id], f"DES={x.name_in_dr4};"), w.itertuples()))
    w["ns"], w["nmax"], w["nv"], w["ndg"] = zip(*N); print("\nNAMED OBJECT against the Gaia positions (JPL):"); near = w[w.ns < 5]
    print(f"  distance: median {w.ns.median():.0f} arcsec, below 60 arcsec: {(w.ns < 60).sum()}, below 5 arcsec: {len(near)} {near.name_in_dr4.tolist()}, not known to JPL: {w.ns.isna().sum()}"); print(f"  those near ones: speed fits {near.nv.tolist()}, V - G {near.ndg.round(1).tolist()}")
    a = w[w.kind == "asteroid"].copy()
    with ThreadPoolExecutor(2) as e: R = list(e.map(lambda x: compare(T[x.source_id], command(x.right_body)), a.itertuples()))
    a["rs"], a["rmax"], a["rv"], a["rdg"] = zip(*R); hv = a.rv.notna(); hg = a.rdg.notna()
    print(f"\nOTHER ASTEROID ({len(a)}): largest distance per source: median {a.rmax.median():.2f}, 95% {a.rmax.quantile(.95):.2f}, maximum {a.rmax.max():.2f} arcsec"); print(f"  speed measured {hv.sum()}, fits the other asteroid {(a.rv == True).sum()}, fits the named one {(a.nv == True).sum()}")
    print(f"  brightness measured {hg.sum()}: other asteroid V - G median {a.rdg.median():.2f}, within 1 mag {(a.rdg.abs() < 1).sum()}; named object V - G median {a.ndg[hg].median():.1f}, within 1 mag {(a.ndg[hg].abs() < 1).sum()}"); two = (a.rv == True) | (a.rdg.abs() < 1); print("  place and a second sign:", two.sum())
    mo = tr[tr.source_id.isin(w.source_id[w.kind == "moon"])].copy(); NM = dict(Io=501, Europa=502, Ganymede=503, Callisto=504, Amalthea=505, Himalia=506, Elara=507, Pasiphae=508, Sinope=509, Lysithea=510, Carme=511, Ananke=512, Leda=513, Thebe=514, Mimas=601, Enceladus=602, Tethys=603, Dione=604, Rhea=605, Titan=606, Hyperion=607, Iapetus=608, Phoebe=609, Helene=612, Telesto=613, Calypso=614, Ariel=701, Umbriel=702, Titania=703, Oberon=704, Miranda=705, Sycorax=717, Triton=801, Nereid=802)
    mo = mo.merge(m[["transit_id", "moon"]], on="transit_id", how="left"); D = np.full(len(mo), np.nan); V = D.copy()
    for k, g in mo.sort_values("t").groupby("moon"): h = jpl(str(NM[k]), g.t.values); D[g.index] = sep(g.ra.values, g.dec.values, h[:, 0], h[:, 1]); V[g.index] = h[:, 4]
    mo["d"] = D; mo["dg"] = V - mo.G; print(f"\nMOONS: {mo.source_id.nunique()} sources, {len(mo)} transits, all {(mo.d < 1).sum()} within 1 arcsec of the moon in the table; median {mo.d.median():.3f}, maximum {mo.d.max():.2f} arcsec; V - G median {mo.dg.median():.2f} (n = {mo.dg.notna().sum()}); different moons: {mo.moon.nunique()}; sources with more than one moon: {(mo.groupby('source_id').moon.nunique() > 1).sum()}")
    x = mo[mo.source_id == -4275134496].iloc[0]; h = jpl("506", x.t)[0]; print(f"  2014 HJ197 = Himalia: place {x.d:.2f} arcsec, speed along the scan {x.v:.2f} +- {x.ev:.2f} (Himalia {h[2]*np.sin(x.pa)+h[3]*np.cos(x.pa):.2f}) arcsec/h, G {x.G:.2f}, Himalia V {h[4]:.2f}, 2014 HJ197 V {jpl('DES=2014 HJ197;', x.t)[0][4]:.2f}")
    x = mo[mo.source_id == -4270503626]; print("  2024 WF32:", len(x), "transits on", x.moon.nunique(), "moons:", ", ".join(x.moon.unique()))
    st = w[w.kind == "star"]; n = 0
    for x in st.itertuples():
        ok = False
        for y in T[x.source_id].itertuples():
            g = tap(f"select ra,dec,pmra,pmdec from gaiadr4.gaia_source where 1=contains(point(ra,dec),circle({y.ra:.6f},{y.dec:.6f},0.001))"); yr = (y.t - 2457936.875) / 365.25
            if len(g) and abs(y.v) < 2 and sep(y.ra, y.dec, g.ra + g.pmra.fillna(0) / 3.6e6 * yr / np.cos(np.radians(y.dec)), g.dec + g.pmdec.fillna(0) / 3.6e6 * yr).min() < .2: ok = True
        n += ok
    print(f"\nSTARS: {n} of {len(st)} sources have a transit without motion (below 2 arcsec/h) within 0.2 arcsec of a Gaia DR4 star")
    z = tap("select source_id,denomination,number_mp from gaiadr4.sso_source where type=3 and mod(source_id,1000)=-66"); z = z[~z.source_id.isin(w.source_id)]; z = pd.concat([z[z.number_mp > 0].sort_values("source_id").iloc[::max(1, (z.number_mp > 0).sum() // 150)][:150], z[z.number_mp <= 0].sort_values("source_id")[:150]]); C = transits(z.source_id.tolist()); C = {k: g.sort_values("t").iloc[:1] for k, g in C.groupby("source_id")}; z = z[z.source_id.isin(C)]
    with ThreadPoolExecutor(2) as e: Q = list(e.map(lambda x: compare(C[x.source_id], f"{x.number_mp};" if x.number_mp > 0 else f"DES={x.denomination.upper()};"), z.itertuples()))
    z["s"], _, z["v"], z["dg"] = zip(*Q)
    for k, g in z.groupby(z.number_mp > 0): print(f"CONTROL, {'numbered' if k else 'unnumbered'} names not in the table: {len(g)}, within 1.5 arcsec of their own JPL place {(g.s < 1.5).sum()}, median {g.s.median():.2f} arcsec, speed fits {(g.v == True).sum()} of {g.v.notna().sum()}, others: {g[~(g.s < 1.5)][['denomination', 's']].round(1).values.tolist()}")
    bad = []
    if len(a) - (a.rmax < 1.5).sum() > 3: bad.append("asteroid places")
    if two.sum() < .9 * len(a): bad.append("second signs")
    if (mo.d < 1).sum() != len(mo): bad.append("moons")
    if n < len(st): bad.append("stars")
    if ((w.ns < 5) & ~(w.ndg > 2)).sum(): bad.append("named object fits")
    print("\nRESULT:", "all claims reproduced" if not bad else "NOT reproduced: " + ", ".join(bad)); return len(bad)
if __name__ == "__main__": sys.exit(main())
