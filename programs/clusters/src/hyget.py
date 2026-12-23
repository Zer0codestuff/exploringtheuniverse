"""Round 5 goal 1: Hyades stars from the local all-sky store (G < 16, own fits, so complete for binaries). Wide window. -> data/clusters/r5/hy.parquet"""
import sys, os, numpy as np, pandas as pd, pyarrow.parquet as pq, healpy as hp; sys.path[:0] = ["programs/clusters/src", "programs/allsky"]
from ocsel import index
K = 4.740470463; CL = os.environ.get("CL", "hyades"); D = "data/clusters/r5/" + ("" if CL == "hyades" else CL + "/"); os.makedirs(D, exist_ok=True)
CT = dict(praesepe=dict(ra=130.0881, dec=19.6659, plx=5.404, pmra=-35.943, pmdec=-12.903, rv=33.94), pleiades=dict(ra=56.6798, dec=24.1085, plx=7.378, pmra=19.955, pmdec=-45.457, rv=5.34), comaber=dict(ra=186.0172, dec=26.4227, plx=11.709, pmra=-12.155, pmdec=-8.855, rv=-.17), alphaper=dict(ra=51.3319, dec=49.1187, plx=5.741, pmra=22.918, pmdec=-25.463, rv=-.87))      # Hunt & Reffert 2023
C0 = {"hyades": dict(ra=67.985, dec=17.012, plx=21.052, pmra=101.005, pmdec=-28.490, rv=39.96), **CT}[CL]      # centre and motion: Gaia Collaboration, Babusiaux+ 2018, table A.3
def triad(ra, de): a, b = np.radians(ra), np.radians(de); return np.stack([-np.sin(a), np.cos(a), 0 * a], -1), np.stack([-np.sin(b) * np.cos(a), -np.sin(b) * np.sin(a), np.cos(b)], -1), np.stack([np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)], -1)
e0, n0, r0 = triad(C0["ra"], C0["dec"]); V0 = K / C0["plx"] * (C0["pmra"] * e0 + C0["pmdec"] * n0) + C0["rv"] * r0; X0 = r0 * 1000 / C0["plx"]
def add(d):
    e, n, r = triad(d.ra0.values, d.dec0.values); X = r * (1000 / d.plx.values)[:, None]; k = K / d.plx.values; d["vE"], d["vN"] = k * d.pmra - e @ V0, k * d.pmdec - n @ V0; d["dv"] = np.hypot(d.vE, d.vN); d["r"] = np.linalg.norm(X - X0, axis=1); d["rs"] = 1000 / C0["plx"] * np.sin(np.arccos(np.clip(r @ r0, -1, 1))); d["rvexp"] = r @ V0; return d
if __name__ == "__main__":
    X = index(); v = hp.ang2vec(C0["ra"], C0["dec"], lonlat=True); p = hp.query_disc(64, v, np.radians(40 if CL == "hyades" else min(1.3 * np.degrees(np.arctan(15 * C0["plx"] / 1000)), 40)), inclusive=True, nest=True); u = np.unique(p >> 8); files = [n for n, a, b in zip(X.name, X.lo, X.hi) if ((u >= a >> 55) & (u <= b >> 55)).any()]; print("files", len(files), flush=True); R = []
    for n in files:
        t = pq.read_table(f"data/allsky/stat/{n}.parquet", columns=["nt", "c5", "c7", "c9", "plx", "eplx", "pmra", "pmdec", "acc_ra", "acc_de"]).to_pandas(); t["row"] = np.arange(len(t)); t = t[(t.plx > max(11 if CL == "hyades" else .75 * C0["plx"], 0)) & (t.plx < 3 * C0["plx"]) & (t.nt >= 15)]
        if len(t) == 0: continue
        s = pq.read_table(f"data/allsky/src/{n}.parquet").to_pandas().iloc[t.row.values].reset_index(drop=True).drop(columns=["ntot"], errors="ignore"); s = pd.concat([s, t.reset_index(drop=True)], axis=1); s["file"] = n; R.append(add(s))
    d = pd.concat(R, ignore_index=True); d = d[((d.r < 45) & (d.dv < 12)) | ((d.r < 15) & (d.dv < 40))]; d.to_parquet(D + "hyw.parquet"); print("DONE", len(d))
