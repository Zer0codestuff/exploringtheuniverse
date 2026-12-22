"""Streams, step 4. strate.py expected : contamination from velocities and expected pairs only. strate.py open : the counts."""
import sys, numpy as np, pandas as pd
sys.path[:0] = ["programs/clusters/src"]; import stsel as A, compare as C; from scipy.stats import poisson, gamma, binom
HEAVY = [3, 12, 13, 14, 16, 23, 26, 34, 47, 54, 55, 57, 62, 67, 68, 69, 76, 77, 84]; DWARF = [48, 51, 15, 86, 6, 20, 81]
def contam():
    d = A.atlas(); t = A.table(); O = {}
    for k, s in d.groupby("sid"):
        q = t[t.sid == k].iloc[0]; a, b = np.radians(float(q.apol)), np.radians(float(q.dpol)); a0 = np.radians(float(q.a0)); p = np.array([np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)]); r, e = np.radians(s.ra.values), np.radians(s.dec.values); v = np.c_[np.cos(e) * np.cos(r), np.cos(e) * np.sin(r), np.sin(e)]; x0 = np.cross(p, [0, 0, 1.]); x0 /= np.linalg.norm(x0); y0 = np.cross(p, x0); ph = np.unwrap(np.sort(np.arctan2(v @ y0, v @ x0))); ph = np.arctan2(v @ y0, v @ x0); c = np.angle(np.exp(1j * ph).mean()); ph = np.angle(np.exp(1j * (ph - c)))
        m = (s.erv < 20).values; O[k] = dict(n=len(s), nv=m.sum(), out=np.nan)
        if m.sum() < 8: continue
        x, y, er = ph[m], s.rv.values[m], s.erv.values[m]; best = None; r_ = np.random.default_rng(1); deg = 2 if m.sum() >= 15 else 1
        for _ in range(1500):
            j = r_.choice(len(x), deg + 1, replace=False); c_ = np.polyfit(x[j], y[j], deg); g = np.abs(y - np.polyval(c_, x)) < 25
            if best is None or g.sum() > best[0]: best = (g.sum(), g)
        g = best[1]; c_ = np.polyfit(x[g], y[g], deg); g = np.abs(y - np.polyval(c_, x)) < 30; b16 = (s.G0.values[m] < 16); O[k].update(out=1 - g.mean(), nv16=b16.sum(), out16=1 - g[b16].mean() if b16.sum() else np.nan)
    return pd.DataFrame(O).T
def data():
    d = pd.read_parquet("data/clusters/st/wide.parquet"); e2 = pd.read_parquet("data/clusters/st/wide_ed2.parquet"); a = pd.concat([pd.read_parquet("data/clusters/st/sel_ed2.parquet"), pd.read_parquet("data/clusters/st/sel_a.parquet")]); d = pd.concat([d[~d.source_id.isin(e2.source_id)], e2]); a = a.drop_duplicates("source_id").set_index("source_id"); c = pd.read_parquet("data/clusters/st/sel_c.parquet").drop_duplicates("source_id").set_index("source_id"); al = ((d.P - 1).abs() < .04) | ((d.P - .5).abs() < .015); d["det"] = ((d.T7 > 35) | ((d.To > 45) & ~al)) & (d.s2 < 2.5) & (d.A < 1.3)
    s = pd.concat([a, c]); I = d[d.kind == "inj"]; n = I.groupby("source_id").size(); e = 3 * I[I.det].groupby("source_id").size().reindex(n.index).fillna(0) / n; s["e"] = e.reindex(s.index); j = I[I.det].copy(); j["dv"] = 4.74047 * np.hypot(j.dpx, j.dpy) * s.D.reindex(j.source_id).values; s["keep"] = (j.dv < 6).groupby(j.source_id).mean().reindex(s.index)
    f = d[d.kind == "flip"].groupby("source_id").det.mean(); s["b"] = f.reindex(s.index); x = d[d.kind == "data"].drop_duplicates("source_id").set_index("source_id"); s = s[s.index.isin(x.index)]; s["k"] = x.det.reindex(s.index).astype(int); s = s.join(x[["T7", "To", "P", "A", "s2"]]); t = A.table().set_index("sid"); s["name"] = s.sid.map(t.name); s["feh"] = s.sid.map(pd.to_numeric(t.feh, errors="coerce")); s.loc[s.sid == 900, ["name", "feh"]] = ["ED-2", -2.6]; s["grp"] = np.where(s.sid.isin(HEAVY), "HEAVY", np.where(s.sid.isin(DWARF), "DWARF", np.where(s.feh < -1.0, "LIGHT", "metal-rich"))); return s
if __name__ == "__main__":
    c = contam(); s = data(); F = pd.read_parquet("data/clusters/fieldall.parquet"); r = C.rate(F[F.vphi < 0]); rf = (r[0] - r[3]) / r[2]; ctl = s[s.role == 0]; st = s[s.role == 1].copy(); st["out"] = st.sid.map(c.out16.fillna(c.out)); st.e = st.e.fillna(st.groupby("grp").e.transform("mean")); ctl.e.fillna(ctl.e.mean()); st["x"] = st.e * rf
    print("halo rate per unit exposure", round(rf, 4), "; unevolved halo controls: stars", len(ctl), "expected at that rate %.1f" % (ctl.e.fillna(ctl.e.mean()).sum() * rf)); G = st.groupby("grp")
    for g, z in G: w = z.x; print(f"{g:10s} stars {len(z)} (evolved {z.evolved.sum()}) expected at the field rate {w.sum():.1f}; share of detectable pairs that keep the motion within 6 km/s {np.average(z.keep.fillna(1), weights=z.x):.2f}; velocity outliers {np.average(z.out.fillna(z.out.mean()), weights=z.x):.2f}; false {z.b.fillna(0).sum():.1f}")
    print(st[st.grp.isin(["LIGHT", "HEAVY"])].groupby(["grp", "name"]).agg(n=("x", "size"), exp=("x", "sum"), D=("D", "first"), out=("out", "first")).query("exp > .25").round(2).to_string())
    if sys.argv[1] == "open":
        print("unevolved halo controls found", ctl.k.sum(), "false", ctl.b.sum().round(1))
        for g, z in G: k, x, b = z.k.sum(), z.x.sum(), z.b.fillna(0).sum(); print(f"{g:10s} found {k} expected {x:.1f} false {b:.1f} ratio {(k-b)/x:.2f} 95% {max(gamma.ppf(.025,max(k,1e-9))-b,0)/x:.2f} to {(gamma.ppf(.975,k+1)-b)/x:.2f}")
        print(st[st.k == 1][["grp", "name", "g", "G0", "c0", "MG", "D", "evolved", "rv", "erv", "T7", "To", "P", "A", "s2"]].round(2).sort_values(["grp", "name"]).to_string())
