"""Round 5 goal 1 (a): explanation table for every member that accelerates or shows a Hipparcos-Gaia signal: ratio, DR4 orbit, WDS pair, Gaia neighbour, image."""
import sys, os, re, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src"]; import hyget as H, hybh as Y, hylim as L
W = []
for l in open("data/wds/wdsweb_summ2.txt", encoding="latin1"):
    c = l[112:130]
    if not re.match(r"\d{6}\.\d\d[+-]\d{6}\.\d", c): continue
    ra = 15 * (int(c[:2]) + int(c[2:4]) / 60 + float(c[4:9]) / 3600); de = (int(c[10:12]) + int(c[12:14]) / 60 + float(c[14:18]) / 3600) * (-1 if c[9] == "-" else 1)
    try: sep = float(l[52:57]); m2 = float(l[64:69])
    except ValueError: sep, m2 = float("nan"), float("nan")
    W.append((ra, de, l[10:22].strip(), l[28:32], sep, l[58:63].strip(), m2))
W = pd.DataFrame(W, columns="ra de name last sep m1 m2".split())
def wds(ra, de, plx, amax=1500):
    k = W[(abs(W.de - de) < .003) & (abs(W.ra - ra) * np.cos(np.radians(de)) < .003)]; k = k[~(k.sep * 1000 / plx > amax)]; return "; ".join(f"{a.name_} {a.sep}\" {a.m1}/{a.m2}" for a in k.rename(columns=dict(name="name_")).itertuples())
if __name__ == "__main__":
    m = L.members(); a = pd.read_parquet(Y.D + "hyabc.parquet")[["source_id", "lr", "kP", "kA", "keA", "kjit"]]; m = m.merge(a, on="source_id", how="left"); im = pd.read_parquet(Y.D + "hyimg.parquet") if os.path.exists(Y.D + "hyimg.parquet") else None
    s = m[(m.acc.astype(bool) & m.solution_type.isna()) | ((m.chi2 > 16) & m.solution_type.isna())].copy(); s["wds"] = [wds(z.ra0, z.dec0, z.plx) for z in s.itertuples()]
    if im is not None:
        im["pk"] = np.maximum(im.pk150, im.pk300) / im.f; q = im[im.kind == "quiet"]; s = s.merge(im[["source_id", "pk", "r150"]], on="source_id", how="left"); print("quiet images: peak at 0.15-0.6 arcsec over flux, quantiles 50/90/max", np.percentile(q.pk, [50, 90, 100]).round(1), len(q))
    s["cls"] = np.where(s.lr < -1.3, "excluded", np.where(s.lr > 1, "BH?", np.where(s.lr.notna(), "open", "HG only"))); print(s.cls.value_counts().to_dict(), "| members accelerating with DR4 orbit", (m.acc.astype(bool) & m.solution_type.notna()).sum()); pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 70)
    print(s[s.cls != "excluded"].sort_values("lr", ascending=False)[["source_id", "g", "m1", "r", "dv", "drv", "pull", "lr", "kP", "kA", "keA", "kjit", "smax", "rbh", "ipd_frac_multi_peak"] + (["pk", "r150"] if im is not None else []) + ["wds"]].round(2).to_string()); s.to_parquet(Y.D + "hyexp.parquet")
