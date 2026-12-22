"""Binary counts against cluster velocity dispersion from wide.parquet, with efficiency from the injections and false alarms from the sign flips.
Hardness x = G M1 M2 / (2 a) / (m sigma_loc^2), m = 0.5 Msun, sigma_loc = sigma0 / (1 + rrh^2)^(1/4) (Plummer)."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import gctab as gt
T7, TO = 35, 45; G = 4.30091e-3 * 206265
def load():
    d = pd.read_parquet("data/clusters/wide.parquet"); s = pd.read_parquet("data/clusters/stars.parquet").set_index("source_id"); c = gt.load().set_index("name")
    d = d.join(s[["cluster", "D", "sig0", "rrh", "phot_g_mean_mag", "bp_rp", "dv", "edv", "drv", "radial_velocity_error", "vesc", "parallax", "zplx", "ruwe", "ipd_frac_multi_peak", "ipd_gof_harmonic_amplitude", "ra", "dec"]], on="source_id"); d["sl"] = d.sig0 / (1 + d.rrh ** 2) ** .25
    al = (d.P - 1).abs() < .04; al |= (d.P - .5).abs() < .015; d["det"] = ((d.T7 > T7) | ((d.To > TO) & ~al)) & (d.s2 < 2.5) & (d.A < 1.3) ; d["ia"] = ((.8 + d.iM2) * d.iP ** 2) ** (1 / 3); d["x"] = G * .8 * d.iM2 / (2 * d.ia) / (.5 * d.sl ** 2)
    d["rvok"] = d.drv.abs() < 2.5 * np.sqrt(d.sl ** 2 + d.radial_velocity_error ** 2 + 16); d["rvbad"] = d.drv.notna() & ~d.rvok; d["pmok"] = d.dv < 3 * np.sqrt(2) * np.sqrt(d.sl ** 2 + d.edv ** 2 / 2 + 9)
    return d
if __name__ == "__main__":
    d = load(); print(d.groupby("kind").agg(n=("det", "size"), det=("det", "sum"), T7=("T7", lambda x: (x > T7).sum()), To=("To", lambda x: (x > TO).sum()))); pd.set_option("display.width", 250)
    for nm, m in (("pm member", d.pmok & ~d.rvbad), ("pm + rv member", d.pmok & d.rvok)):
        q = d[m].copy(); q["sb"] = pd.cut(q.sl, [0, 3, 4, 5, 7, 9, 18]); i = q[(q.kind == "inj")]; R = q[q.kind == "data"].groupby("sb").agg(stars=("det", "size"), det=("det", "sum"), ncl=("cluster", "nunique")); R["flip/3"] = (q[q.kind == "flip"].groupby("sb").det.sum() / 3).round(2)
        for a, b in ((.4, 3), (3, 30), (30, 400)): R[f"eff {a}-{b}"] = i[i.iP.between(a, b)].groupby("sb").det.mean().round(3)
        R["f/dex %"] = (100 * (R.det - R["flip/3"]) / R.stars / ((np.log10(3 / .4)) * R["eff 0.4-3"] + R["eff 3-30"])).round(2); print(nm); print(R.to_string())
