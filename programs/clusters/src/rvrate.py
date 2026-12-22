"""B0: field over cluster companion rate against orbital period from epoch velocities (rvorb.parquet).
Host rule, same for both: red giants only (no clump, HB: M_G0 0.1 to 0.9 needs (BP-RP)0 > 1.2; (BP-RP)0 > 0.85 always), radius below half the Roche radius at the detected period (0.8 + 0.4 Msun). Detection T > TC. exposure from injections binned by DETECTED period."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); from scipy.stats import beta; import gctab as gt
TC = 28.; PB = [15, 20, 60, 146, 500, 1000, 2000]
def load():
    d = pd.read_parquet("data/clusters/rvorb.parquet"); p = pd.read_parquet("data/clusters/props.parquet").drop_duplicates("source_id").set_index("source_id"); d = d.join(p[["cluster", "MG0", "c0", "Rs", "D", "phot_g_mean_mag", "feh", "vt"]], on="source_id"); d["cl"] = d.cluster != "FIELD"
    f = pd.read_parquet("data/clusters/field90.parquet"); f = f[(f.vt > 200) & (f.parallax / f.parallax_error > 7) & (f.parallax_error < .04) & f.D.between(2.2, 9)]; s = pd.read_parquet("data/clusters/stars.parquet").set_index("source_id"); s = s[s.mem]; s["sl"] = s.sig0 / (1 + s.rrh ** 2) ** .25
    ok = (s.dv < 3 * np.sqrt(2) * np.sqrt(s.sl ** 2 + s.edv ** 2 / 2 + 9)) & ~(s.drv.abs() > 2.5 * np.sqrt(s.sl ** 2 + s.radial_velocity_error ** 2 + 16)) & s.D.between(2.2, 9.5) & (s.cluster != "2MASS-GC01"); d = d[d.source_id.isin(f.source_id) | d.source_id.isin(s.index[ok])]
    d = d.join(s[["rrh", "sl", "drv", "phot_variable_best_class"]], on="source_id"); a = 215.03 * (1.2 * (d.P / 365.25) ** 2) ** (1 / 3); d["fill"] = d.Rs / (.4400 * a); d["host"] = (d.fill < .5) & (d.c0 > .85) & ((d.c0 > 1.2) | ~d.MG0.between(.1, .9)) & (d.MG0 > -2.5); d["det"] = d.host & (d["T"] > TC) & (d.P < 1990) & (d.n >= 8); r = pd.read_parquet("data/clusters/retro.parquet", columns=["source_id"]).source_id; d["retro"] = d.source_id.isin(r); return d
def tab(d, lo, hi):
    n = d[d.kind == "inj"].groupby("source_id").size(); D = d[d.kind == "data"]; i = d[(d.kind == "inj") & d.det & d.P.between(lo, hi)]; e = (np.log10(2000 / 15) / i.source_id.map(n)).sum() * len(D) / max(D.source_id.isin(n.index).sum(), 1); fl = d[(d.kind == "flip")]; return (D.det & D.P.between(lo, hi)).sum(), len(D), e, (fl.det & fl.P.between(lo, hi)).sum() / 3
def ratio(a, b, lv=95):
    q = (100 - lv) / 200; k1, k2, e1, e2 = a[0], b[0], a[2], b[2]; g = lambda p: p / (1 - p) * e2 / e1; return (max(k1 - a[3], 0) / e1) / (max(k2 - b[3], 1e-9) / e2), g(beta.ppf(q, k1, k2 + 1)), (g(beta.ppf(1 - q, k1 + 1, k2)) if k2 else np.inf)
if __name__ == "__main__":
    d = load(); print(d[d.kind == "data"].groupby("cl").agg(n=("T", "size"), det=("det", "sum")))
    for lab, F in (("all field", d[~d.cl]), ("retrograde", d[~d.cl & d.retro])):
        print("==", lab)
        for lo, hi in list(zip(PB[1:-1], PB[2:])) + [(20, 146), (146, 2000), (20, 2000)]: x, y = tab(F, lo, hi), tab(d[d.cl], lo, hi); print(f"P {lo:4d}-{hi:4d} d  field {x[0]:4d} (false {x[3]:.1f}) exposure {x[2]:7.0f} rate {100*(x[0]-x[3])/x[2]:5.2f} %/dex | cluster {y[0]:3d} (false {y[3]:.1f}) exposure {y[2]:6.0f} rate {100*(y[0]-y[3])/y[2]:5.2f} | ratio {ratio(x, y)[0]:.2f} ({ratio(x, y)[1]:.2f} to {ratio(x, y)[2]:.2f}), expected at field rate {(x[0] - x[3]) / x[2] * y[2]:.1f}")
    q = d[d.cl & (d.kind == "data") & (d["T"] > 20)].sort_values("T", ascending=False); w = pd.read_parquet("data/clusters/wide.parquet"); w = w[w.kind == "data"].drop_duplicates("source_id").set_index("source_id"); q = q.join(w[["T7", "To", "P"]].rename(columns=dict(P="Pastro")), on="source_id"); print(q[["source_id", "cluster", "MG0", "c0", "Rs", "rrh", "T", "n", "P", "K", "s1", "gap", "me", "drv", "fill", "host", "det", "phot_variable_best_class", "T7", "To", "Pastro"]].round(2).to_string())
