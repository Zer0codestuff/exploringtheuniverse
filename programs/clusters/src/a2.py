"""Kill test A2: metallicity. Field [M/H] from XP (Andrae+ 2023), put on the Harris scale with the cluster medians; expected cluster detections at the field rate of the same metallicity."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import compare as C, props as Pr
from scipy.stats import beta
c, f = C.load(); a = pd.read_parquet("data/clusters/andrae.parquet"); m = pd.read_parquet("data/clusters/dr3nb.parquet"); m = m[m.probable_match].sort_values("angular_distance").drop_duplicates("source_id"); xp = m.merge(a[["source_id", "mh_xgboost"]].rename(columns=dict(source_id="dr3_source_id")), on="dr3_source_id").drop_duplicates("source_id").set_index("source_id").mh_xgboost
p = pd.read_parquet("data/clusters/props.parquet").drop_duplicates("source_id").set_index("source_id"); gs = pd.read_parquet("data/clusters/ap_ApRvs.parquet", columns=["source_id", "mh_gspspec_calib"]).set_index("source_id").mh_gspspec_calib; k = pd.read_parquet("data/clusters/field_kin.parquet")
for d in (c, f): d["xp"] = d.source_id.map(xp); d["gs"] = d.source_id.map(gs)
c["feh"] = c.source_id.map(p.feh); f["vphi"] = f.source_id.map(k.set_index("source_id").vphi if "source_id" in k else k.vphi)
s = c[c.kind == "data"].drop_duplicates("source_id"); t = s.groupby("cluster").agg(feh=("feh", "first"), n=("xp", "count"), xp=("xp", "median"), sd=("xp", "std"), gs=("gs", "median")); t = t[(t.n >= 15) & t.feh.notna()]; z = np.polyfit(t.xp, t.feh, 1, w=np.sqrt(t.n)); print(t.round(2).to_string()); print("Harris = %.3f XP + %.3f, scatter %.2f" % (*z, (t.feh - np.polyval(z, t.xp)).std())); f["Z"] = np.polyval(z, f.xp)
q = f[f.kind == "data"]; print("XP coverage: field %.2f cluster %.2f" % (q.xp.notna().mean(), s.xp.notna().mean())); print("field [Fe/H] percentiles 5 25 50 75 95:", q.Z.quantile([.05, .25, .5, .75, .95]).round(2).tolist(), "| retrograde", q[q.vphi < 0].Z.quantile([.05, .25, .5, .75, .95]).round(2).tolist(), "| clusters", s.feh.quantile([.05, .25, .5, .75, .95]).round(2).tolist())
print("thick disc by orbit and metallicity (vphi > 150, Fe/H > -1): %.3f of all; vphi > 150: %.3f; Fe/H > -0.5: %.3f" % (((q.vphi > 150) & (q.Z > -1)).mean(), (q.vphi > 150).mean(), (q.Z > -.5).mean()))
B = [(-3.5, -1.9), (-1.9, -1.6), (-1.6, -1.35), (-1.35, -1.0), (-1.0, -.6), (-.6, .6)]
def run(F, lab):
    print("==", lab); ex = v = 0; kc = ec = 0
    for lo, hi in B:
        x, y = C.rate(F[F.Z.between(lo, hi)]), C.rate(c[c.feh.between(lo, hi)]); rf = (x[0] - x[3]) / x[2]; ex += rf * y[2]; v += (np.sqrt(max(x[0], 1)) / x[2] * y[2]) ** 2; kc += y[0] - y[3]; C.show(f"  field [Fe/H] {lo}..{hi}", x); C.show("     clusters", y); print("     ratio %.2f (%.2f to %.2f)" % C.ratio(x, y) if y[0] else "     ratio > %.2f" % C.ratio(x, y)[1])
    rng = np.random.default_rng(1); S = rng.normal(ex, np.sqrt(v), 40000) / rng.gamma(kc + .5, 1, 40000); print("  expected in clusters at the metallicity-matched field rate %.0f +- %.0f, found (net) %.1f: ratio %.2f (95%% %.2f to %.2f)" % (ex, np.sqrt(v), kc, ex / kc, *np.percentile(S, [2.5, 97.5])))
run(f, "all field"); run(f[f.vphi < 0], "retrograde"); run(f[f.vphi < 100], "vphi < 100")
print("rate in the field below and above [Fe/H] = -1:"); [C.show(n, C.rate(f[g])) for n, g in (("Fe/H < -1", f.Z < -1), ("Fe/H > -1", f.Z > -1), ("no XP", f.Z.isna()), ("retro < -1", (f.vphi < 0) & (f.Z < -1)), ("retro > -1", (f.vphi < 0) & (f.Z > -1)))]
f0 = f.assign(Zb=pd.cut(f.Z, [b[0] for b in B] + [.6], labels=False)); rb = {i: C.rate(f0[f0.Zb == i]) for i in range(len(B))}; print("cluster by cluster: expected at the field rate of its [Fe/H], found")
for n, g in c.groupby("cluster"):
    y = C.rate(g); fe = g.feh.iloc[0]
    if y[2] < 60 or np.isnan(fe): continue
    i = min(max(np.digitize(fe, [b[0] for b in B]) - 1, 0), len(B) - 1); x = rb[i]; print(f"  {n:10s} Fe/H {fe:5.2f} stars {y[1]:5d} expected {(x[0]-x[3])/x[2]*y[2]:5.1f} found {y[0]:2d} (false {y[3]:.2f})")
