"""Add the OGLE bulge (Mroz et al. 2019) and Galactic plane (Mroz et al. 2020) events to the target list, with predicted theta_E precision, and rebuild the DataLink priority list."""
import sys, os, shutil, pandas as pd, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import ogle; R = ogle.R
def table(f, ews, gd):
    L = []
    for l in open(f):
        if l.startswith("#") or len(l) < 150: continue
        p = l.split(); L.append((p[0], *(float(p[k]) for k in (5, 6, 9, 10, 11, 12, 13)), p[-1]))
    d = pd.DataFrame(L, columns="ev rad ded t0 tE u0 Is fs ews".split()); d["fbl"] = d.fs.clip(.02, 1); d["Ibl"] = d.Is + 2.5 * np.log10(d.fs.clip(.02, 2)); d["dir"] = gd; d["t"] = (d.t0 - 2457936.875) / 365.25; d["I0"] = d.Is; return d
def predict(T, g=np.random.default_rng(1)):
    out = []
    for r in T.itertuples():
        s = max(.06, .1 * 10 ** (.25 * (r.phot_g_mean_mag - 16))); te = r.tE / 365.25; v = []
        for k in range(4):
            t = np.sort(g.uniform(-2.9, 2.55, 60)); th = g.uniform(0, 2 * np.pi, 60); fw = np.sin(2 * np.pi * t) * np.sin(th) + .3 * np.cos(2 * np.pi * t) * np.cos(th); ph = g.uniform(0, 2 * np.pi); x = (t - r.t) / te; a = x * np.sin(ph) + r.u0 * np.cos(ph); b = x * np.cos(ph) - r.u0 * np.sin(ph); u2 = a * a + b * b
            A = (u2 + 2) / np.sqrt(u2 * (u2 + 4) + 1e-9); f = r.fbl * A / (r.fbl * A + 1 - r.fbl); d = (np.sin(th) * a + np.cos(th) * b) / (u2 + 2) * f; X = np.c_[np.sin(th), np.cos(th), fw, t * np.sin(th), t * np.cos(th)]
            if r.fbl < .97: X = np.c_[X, np.sin(th) * (1 - f), np.cos(th) * (1 - f)]
            c = np.linalg.lstsq(X, d, rcond=None)[0]; v.append(((d - X @ c) ** 2).sum())
        out.append(s / np.sqrt(np.mean(v) + 1e-12))
    return np.array(out)
if __name__ == "__main__":
    O = R + "/data/ogle/"; d = pd.concat([table(O + "maps/table3.dat", 1, "maps/phot"), table(O + "gd/table_B1.txt", 0, "gd/data")], ignore_index=True); print(len(d)); d = d[(d.tE > 20) & (d.Ibl < 18.8) & (d.t > -4) & (d.t < 3.5)].reset_index(drop=True); print("selected", len(d))
    c = O + "more_match.parquet"
    if not os.path.exists(c): g = ogle.bulk_cone(d.rad.values, d.ded.values, 1., 2); g.merge(d, left_on="j", right_index=True).to_parquet(c)
    m = pd.read_parquet(c); m["gi"] = m.phot_g_mean_mag - m.Ibl; m = m[(m.sep < .5) & (m.gi < 4.5) & (m.gi > -.8) & (m.phot_g_mean_mag < 19.6)].sort_values("sep").drop_duplicates("ev"); V = pd.read_parquet(R + "/data/allsky/cat/VariMicrolensing.parquet"); m["dpac"] = m.source_id.isin(V.source_id)
    for r in m.itertuples(): shutil.copyfile(f"{O}{r.dir}/{r.ev}.dat", f"{O}lc/{r.ev}.dat") if os.path.exists(f"{O}{r.dir}/{r.ev}.dat") else print("no lc", r.ev)
    m["sthE"] = predict(m); T = pd.read_parquet(O + "targets.parquet"); T = T[~T.source_id.isin(m.source_id) & ~T.ev.isin(m.ev)]; T = pd.concat([T, m], ignore_index=True); T["sn7"] = 7 * T.tE / 365.25 / T.sthE; T.to_parquet(O + "targets.parquet"); print("new", len(m), "total", len(T), {c: int((T.sn7 > c).sum()) for c in (1, 2, 3, 5, 10)}, "dpac share sn7>3", T[T.sn7 > 3].dpac.mean())
    T = T.sort_values("sn7", ascending=False); open(R + "/data/lensing/prio.txt", "w").write("\n".join(map(str, T[T.sthE < 3].source_id)) + "\n")
