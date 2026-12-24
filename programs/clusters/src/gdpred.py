"""Round 9b: what the models say: spread across the stream against spread along the line of sight, thin stream and wide part, treated like the data"""
import warnings; warnings.filterwarnings("ignore"); import glob, numpy as np, pandas as pd, sys; sys.path.insert(0, "programs/clusters/src"); import gdmodel as g, ejorb as J
VS = g.RG @ g.SV
def sig(x, cut):
    x = x[np.abs(x - np.median(x)) < cut]
    for _ in range(3): x = x[np.abs(x - x.mean()) < cut]
    return x.std() if len(x) > 7 else np.nan
def prep(f):
    z = np.load(f); f1, f2, d, m1, m2, v = z["o"].astype(float); o = (f1 > -70) & (f1 < 10) & (np.abs(f2) < 12) & (d < 14); f1, f2, d, m1, m2, v = [a[o] for a in (f1, f2, d, m1, m2, v)]; T = lambda y, w: np.polyval(np.polyfit(f1[w] / 50, y[w], 4), f1 / 50); w = np.ones(len(f1), bool)
    if len(f1) < 60: return None
    for _ in range(12):
        r = f2 - T(f2, w); s = 1.4826 * np.median(np.abs(r[w])); w = np.abs(r) < max(3 * s, .3)
    a, b = np.radians(f1), np.radians(f2); q = np.array([-np.sin(b) * np.cos(a), -np.sin(b) * np.sin(a), np.cos(b)]); vq = VS @ q; dt = T(d, w); mo = m2 + vq / J.k * (1 / dt - 1 / d); y = J.k * dt * mo; pp = np.array([-np.sin(a), np.cos(a), 0 * a]); ya = J.k * dt * (m1 + (VS @ pp) / J.k * (1 / dt - 1 / d)); return dict(a=ya - T(ya, w), fs=float(z["fs"]), comp=float(z["comp"]), f1=f1, r2=f2 - T(f2, w), v=v - T(v, w), u=y - T(y, w), ut=J.k * d * m2 - T(J.k * d * m2, w), d=d / dt - 1, core=w)
if __name__ == "__main__":
    R = []
    for f in sorted(glob.glob("data/clusters/r10/sim/s*.npz")):
        p = prep(f)
        if p is None or ((p["f1"] > -60) & (p["f1"] < 0)).sum() < 40: print("too few stars in the window", f[-9:], float(np.load(f)["fs"])); continue
        i = (p["f1"] > -60) & (p["f1"] < 0); thin = i & (np.abs(p["r2"]) < .5); wide = i & (np.abs(p["r2"]) > .8); r = dict(fs=p["fs"], comp=p["comp"], n=i.sum(), width=sig(p["r2"][i], 1.5), fw=wide.sum() / max(i.sum(), 1), sV=sig(p["v"][thin], 30), sU=sig(p["u"][thin], 30), sUt=sig(p["ut"][thin], 30), wV=sig(p["v"][wide], 30), wU=sig(p["u"][wide], 30), depth=100 * sig(p["d"][thin], .2))
        for k, (a, b) in enumerate(((-60, -40), (-40, -20), (-20, 0))): j = thin & (p["f1"] > a) & (p["f1"] < b); r["V%d" % k], r["U%d" % k] = sig(p["v"][j], 30), sig(p["u"][j], 30)
        R.append(r)
    R = pd.DataFrame(R); R.to_parquet("data/clusters/r10/pred.parquet"); print(R.groupby(["fs", "comp"]).median().round(2).to_string())
    x = np.concatenate([R["V%d" % k] for k in range(3)]); y = np.concatenate([R["U%d" % k] for k in range(3)])
    for a, b in ((0, .7), (.7, 1.5), (1.5, 2.5), (2.5, 3.5), (3.5, 5), (5, 8)): w = (x > a) & (x < b); print("bins with line-of-sight spread %.1f-%.1f km/s: n %3d, across: median %.2f, 5 to 95 percent %.2f to %.2f" % (a, b, w.sum(), np.nanmedian(y[w]), *np.nanpercentile(y[w], [5, 95])) if w.sum() > 3 else "bins %.1f-%.1f: %d" % (a, b, w.sum()))
    w = R.wV.between(4.5, 7.5); print("wide part with 4.5 to 7.5 km/s along the line of sight: n %d, across median %.2f, range %.2f to %.2f" % (w.sum(), R.wU[w].median(), R.wU[w].min(), R.wU[w].max()))
