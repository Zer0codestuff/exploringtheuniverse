"""Round 7: chance pairs per 943 stars by distance, with a smooth metallicity match (every metallicity of the sample against every cluster of a fake pair)."""
import re, numpy as np, pandas as pd
D = "data/clusters/r7/"; s = pd.read_parquet(D + "near_stars.parquet"); r = pd.concat([pd.read_parquet(D + f"near_{k}.parquet") for k in (0, 1)]).merge(s, on="source_id"); f = pd.read_parquet(D + "fast.parquet").drop_duplicates("source_id").set_index("source_id"); m = pd.read_parquet(D + "fast_feh.parquet").drop_duplicates("source_id").set_index("source_id"); fe = m.mh_gspspec_calib.fillna(m.mh_gspphot); fd = 1 / f.plx.reindex(fe.index)
L = open("data/clusters/mwgc.dat").read().split("\n"); i = [k for k, l in enumerate(L) if "[Fe/H]" in l][0]; H = {}; norm = lambda x: re.sub(r"[^A-Z0-9]", "", x.upper().replace("TERZAN", "TER").replace("PALOMAR", "PAL"))
for l in L[i + 1:]:
    if "c        r_c" in l or "v_r" in l: break
    try: H[norm(l[:11])] = float(l[12:19])
    except ValueError: pass
r["fc"] = r.cluster.map(lambda c: H.get(norm(c))); s["d"] = 1 / s.plx; r["d"] = 1 / r.plx; vm = float(__import__("sys").argv[1]) if len(__import__("sys").argv) > 1 else 350; s, r = s[s.vgsr > vm], r[r.vgsr > vm]; rng = np.random.default_rng(4); nf = 28; print("fake pairs", len(r), "stars", len(s))
def go(lo, hi, F, lab):
    a = s[s.d.between(lo, hi)]; b = r[r.d.between(lo, hi)]; p = np.array([np.nan if not np.isfinite(c) else (abs(F - c) < .2).mean() for c in b.fc]); p = np.where(np.isnan(p), np.nanmean(p), p); per = pd.Series(p).groupby([b.rot.values, b.mir.values]).sum(); w = p.sum() / nf / len(a) * 943
    bs = [np.nansum(p[np.isin(b.source_id, x)]) for x in ()]; e = np.sqrt((p**2).sum()) / nf / len(a) * 943; print("%-34s stars %4d pairs %4d: per 943 stars %.1f pairs, matched %.2f +- %.2f" % (lab, len(a), len(b), len(b) / nf / len(a) * 943, w, e)); return w
fa = fe.values
for lo, hi in ((0, 1), (1, 1.6), (0, 2), (2, 3), (3, 4), (4, 5), (0, 5)):
    go(lo, hi, fe[fd.between(max(lo, 0), hi if hi > 1 else 1.6)].values, f"{lo}-{hi} kpc, own metallicities")
go(0, 2, fa[fa < -1], "0-2 kpc, only [M/H] < -1"); go(0, 2, fa[fa < -2], "0-2 kpc, only [M/H] < -2"); go(0, 5, fa[fa < -1], "0-5 kpc, only [M/H] < -1")
x = r[r.cluster == "NGC_7078"]; print("M15 alone per star: %.1e (paper 1.24e-5), nearer than 2 kpc %.1e" % (len(x) / nf / len(s), (x.d < 2).sum() / nf / (s.d < 2).sum())); print(r[r.d < 2].cluster.value_counts().head(8).to_dict()); print("match share by cluster type: share of fake pairs with [Fe/H] of the cluster < -2: %.3f" % (r.fc < -2).mean())
