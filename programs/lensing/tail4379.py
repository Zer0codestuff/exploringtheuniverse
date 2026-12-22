"""Is the ZTF tail of 4379409552792501376 (March to Oct 2018) lensing or a yearly systematic? Binned light curve in the same months of 2018 and of later years, per band and camera level from 2020 on."""
import sys, numpy as np, pandas as pd; sys.path[:0] = [".", "programs/lensing"]; sys.dont_write_bytecode = True; import joint_ground as J
s = "4379409552792501376"; z = pd.read_csv(f"data/lensing/auto/{s}/ground.csv.gz"); print(z.groupby("series").t.agg(["min", "max", "size"])); st = pd.read_csv(f"data/lensing/auto/{s}/stars.csv").iloc[0]
M = {m: pd.read_parquet(f"data/lensing/auto/{s}/joint_dark{e}.parquet") for m, e in (("all", ""), ("no ZTF", "_nogr"))}; print(M["all"].columns.tolist())
for lab, x in z[z.series.str.startswith("ZTF")].groupby("series"):
    x = x.copy(); off = x[x.t > 2.5].groupby("camera").star.median(); x["y"] = -(x.star - x.camera.map(off)); c = [k for k in x if k[0] == "c" and k[1:].isdigit()]; yr = np.floor(x.t + .5).astype(int) + 2017; x["mon"] = np.floor(((x.t + .5) % 1) * 12 / 2).astype(int)
    for (y, m), q in x.groupby([yr, "mon"]):
        if y > 2022: break
        t = q.t.values; E, N = J.V.sun(t, st.ra, st.dec); pr = []
        for k, d in M.items(): p = np.median([1085.7 * np.log(J.amp([r.t0, r.lntE, r.u0, r.piE_E, r.piE_N], t, E, N)[0]).mean() for r in d.sample(40, random_state=1).itertuples()]); pr.append(p)
        cs = [(-(q[k] - q.camera.map(x[x.t > 2.5].groupby("camera")[k].median()))).mean() for k in c]; print(lab, y, "months %d-%d" % (2 * m + 1, 2 * m + 2), "n %3d star %6.1f +- %4.1f mmag | model all %.1f, without ZTF %.1f | comparison stars scatter %.1f, share above star %.2f" % (len(q), q.y.mean(), q.y.std() / len(q) ** .5, *pr, np.nanstd(cs), np.nanmean(np.array(cs) > q.y.mean())))
print("2018 season minus later seasons, comparison stars (systematic floor for joint_ground.py):")
for lab, x in z[z.series.str.startswith("ZTF")].groupby("series"):
    c = [k for k in x if k[0] == "c" and k[1:].isdigit()]; e = x.t < 1.4; r = []
    for k in ["star"] + c:
        v = -(x[k] - x.camera.map(x[x.t > 1.5].groupby("camera")[k].median())); r.append(v[e].median())
    r = np.array(r); print(lab, "star %.1f; comparison stars median %.1f, robust scatter %.1f, rms %.1f, n %d" % (r[0], np.nanmedian(r[1:]), 1.4826 * np.nanmedian(np.abs(r[1:] - np.nanmedian(r[1:]))), np.nanstd(r[1:]), np.isfinite(r[1:]).sum()), np.round(np.sort(r[1:]), 1))
