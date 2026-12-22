"""Published microlens parallaxes of the long events (tE > 60 d) of the DR4 table and of other published long events: one row per source and published solution.
pubpie.py match   positions, OGLE-IV 2010-2017 catalogue (Mroz et al. 2019) and Galactic plane catalogue (Mroz et al. 2020) within 2 arcsec and 0.4 yr
pubpie.py chains  posterior samples of Golovich et al. (2022) from gdo-microlensing.llnl.gov (thinned to 1000), for the matched events
Papers' tables: pubtab.py. No theta_E of this list is fitted here."""
import os, sys, io, time, requests, numpy as np, pandas as pd
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); os.chdir(R); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]; sys.dont_write_bytecode = True
D = "data/lensing/long/pub"; V = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
def viz(src, cols):
    r = requests.get(V, params={"-source": src, "-out.max": 50000, "-out": cols}, timeout=300); L = [l for l in r.text.split("\n") if l and l[0] != "#"]; return pd.DataFrame([[x.strip() for x in l.split("\t")] for l in L[3:]], columns=[x.strip() for x in L[0].split("\t")])
def deg(a, h): p = a.str.split(expand=True).astype(float); s = np.where(a.str.strip().str.startswith("-"), -1, 1); return s * (p[0].abs() + p[1] / 60 + p[2] / 3600) * (15 if h else 1)
def near(ra, de, ra2, de2):
    f = lambda a, d: np.column_stack([np.cos(np.radians(d)) * np.cos(np.radians(a)), np.cos(np.radians(d)) * np.sin(np.radians(a)), np.sin(np.radians(d))]); from scipy.spatial import cKDTree; d, i = cKDTree(f(ra2, de2)).query(f(ra, de)); return np.degrees(d) * 3600, i
if __name__ == "__main__":
    if sys.argv[1] == "match":
        import long_events; from gdr4 import tap; T = long_events.table(); ids = list(map(int, T.source_id)); G = pd.concat([tap.tap("SELECT source_id,ra,dec,phot_g_mean_mag AS gm,bp_rp,ruwe FROM gaiadr4.gaia_source WHERE source_id IN (%s)" % ",".join(map(str, ids[k:k + 300]))) for k in range(0, len(ids), 300)]); T = T.merge(G, on="source_id", how="left")
        T["t0"] = np.where(T.paczynski0_tmax > 2e6, T.paczynski0_tmax - 2457936.875, T.paczynski0_tmax - 7.5 * 365.25) / 365.25 + 2017.5
        a = viz("J/ApJS/244/29/table3", ["Name", "RAJ2000", "DEJ2000", "t0-best", "tE-best", "u0-best", "Is-best", "fs-best", "EWS"]); a["ra"], a["dec"] = deg(a.RAJ2000, 1), deg(a.DEJ2000, 0); a["t0o"] = 2017.5 + (a["t0-best"].astype(float) - 2457936.875) / 365.25; a["teo"], a["Is"], a["fso"] = a["tE-best"].astype(float), a["Is-best"].astype(float), a["fs-best"].astype(float); a.to_parquet(D + "/mroz19.parquet")
        b = viz("J/ApJS/249/16/tableb1", ["OGLE", "RAJ2000", "DEJ2000", "t0", "tE", "u0", "Is", "fs"]); b["ra"], b["dec"] = deg(b.RAJ2000, 1), deg(b.DEJ2000, 0); b["t0o"] = 2017.5 + (b.t0.astype(float) - 2457936.875) / 365.25; b["teo"] = b.tE.astype(float); b.to_parquet(D + "/mroz20.parquet")
        for k, o, n in (("ogle", a, "Name"), ("gd", b, "OGLE")): d, i = near(T.ra, T.dec, o.ra, o.dec); ok = (d < 2) & (np.abs(o.t0o.values[i] - T.t0) < .4); T[k], T[k + "_te"], T[k + "_sep"] = np.where(ok, o[n].values[i], ""), np.where(ok, o.teo.values[i], np.nan), d
        T["ews"] = np.where(T.ogle != "", a.set_index("Name").EWS.reindex(T.ogle).values, ""); T.to_parquet(D + "/list.parquet"); print(len(T), "OGLE bulge", (T.ogle != "").sum(), "plane", (T.gd != "").sum(), "G < 16", (T.gm < 16).sum(), "G < 17", (T.gm < 17).sum())
        d, i = near(a.ra, a.dec, T.ra, T.dec); L = a[(a.teo > 60) & a.t0o.between(2014.8, 2019.8) & (d > 2)]; print("OGLE tE > 60 d, peak 2014.8 to 2019.8, not in the DR4 list:", len(L), "; I source < 17:", (L.Is < 17).sum())
    if sys.argv[1] == "chains":
        T = pd.read_parquet(D + "/list.parquet"); O = [n for n in T.ogle if n] + sys.argv[2:]; f = D + "/chains.parquet"; P = [pd.read_parquet(f)] if os.path.exists(f) else []; have = set(P[0].name) if P else set()
        for k, n in enumerate(O):
            if n in have: continue
            r = requests.get(f"https://gdo-microlensing.llnl.gov/data/OGLE_IV/{n}/parallax_trace.csv", timeout=120)
            if not r.ok: print(n, r.status_code, flush=True); continue
            c = pd.read_csv(io.StringIO(r.text)); c = c.iloc[:: max(1, len(c) // 1000)].copy(); c["name"] = n; P.append(c); time.sleep(1)
            if k % 20 == 0: print(k, len(O), len(r.content), flush=True); pd.concat(P).to_parquet(f)
        pd.concat(P).to_parquet(f); print("done", pd.concat(P).name.nunique(), list(P[-1].columns))
