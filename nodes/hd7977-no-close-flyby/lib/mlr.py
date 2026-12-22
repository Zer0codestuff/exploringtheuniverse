"""Mass from absolute G: Mamajek dwarf sequence times a smooth correction fitted to Gaia DR4 dynamical masses (resolved_pair_orbit, 480 pairs).
Run once to write data/dynamics/mlr.npz; mass(MG) then interpolates."""
import os, sys, numpy as np, pandas as pd
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../..")); sys.path.insert(0, ROOT); F = os.path.join(os.path.dirname(os.path.abspath(__file__)), "mlr.npz")
ANCH = np.array([[1.0, 2.203], [1.1, 2.157], [4.1, 1.165], [4.2, 1.141], [4.3, 1.118], [4.4, 1.096], [14.4, .096], [14.5, .094], [14.6, .092], [14.7, .091], [15.9, .074], [16.0, .073]])   # 2612.03650 Table 2 (printed rows)
def mass(MG):
    z = np.load(F); return np.exp(np.interp(MG, z["g"], z["lm"]))
def base():
    m, g = [], []
    for l in open(ROOT + "/data/dynamics/mamajek.txt"):
        w = l.split()
        if len(w) > 30 and w[0][:1] in "ABFGKM" and w[0].endswith("V"):
            try: g.append(float(w[13])); m.append(float(w[30]))
            except ValueError: pass
    g, m = np.array(g), np.array(m); i = np.argsort(g); return g[i], np.log(m[i])
if __name__ == "__main__":
    from gdr4.tap import tap_async; from scipy.optimize import least_squares
    p = tap_async("select * from gaiadr4.resolved_pair_orbit", poll=2)
    def phot(c): return tap_async(f"select p.{c} as sid, q.phot_g_mean_mag as g, q.phot_bp_mean_mag as bp, q.phot_rp_mean_mag as rp from gaiadr4.resolved_pair_orbit as p join gaiadr4.all_source_photometry as q on p.{c}=q.source_id", poll=2).drop_duplicates("sid")
    d = p.merge(phot("source_id").rename(columns=dict(sid="source_id", g="g1")), on="source_id").merge(phot("source_id_secondary").rename(columns=dict(sid="source_id_secondary", g="g2")), on="source_id_secondary")
    for k in "12": d["M" + k] = d["g" + k] + 5 * np.log10(d.parallax / 100)
    d["m"] = d.mass_primary + d.mass_secondary; d["em"] = np.maximum((d.mass_primary_upper + d.mass_secondary_upper - d.mass_primary_lower - d.mass_secondary_lower) / 2 / d.m, 0.03)
    g0, l0 = base(); print("Mamajek rows", len(g0), "M_G", g0.min(), g0.max(), "| pairs", len(d))
    kn = np.array([1, 3, 4.5, 6, 7.5, 9, 10.5, 12, 13.5, 16.]); k = (d.em < .25) & d.M1.between(1.5, 15.5) & d.M2.between(1.5, 15.5) & (d.mass_primary > .06) & (d.mass_secondary > .06); d = d[k]
    lm = lambda x, c: np.interp(x, g0, l0) + np.interp(x, kn, c)
    res = lambda c: np.r_[(np.log(np.exp(lm(d.M1, c)) + np.exp(lm(d.M2, c))) - np.log(d.m)) / np.hypot(d.em, .06), (np.log(np.exp(lm(d.M1, c)) / np.exp(lm(d.M2, c))) - np.log(d.mass_primary / d.mass_secondary)) / np.hypot(2 * d.em, .10) * .5, (lm(ANCH[:, 0], c) - np.log(ANCH[:, 1])) / .04, np.diff(c, 2) / .15]
    r = least_squares(res, np.zeros(len(kn)), loss="soft_l1"); c = r.x; C = np.linalg.pinv(r.jac.T @ r.jac)
    g = np.linspace(1, 16, 301); np.savez(F, g=g, lm=lm(g, c), knots=kn, corr=c, err=np.sqrt(np.diag(C)))
    print("pairs used", len(d)); print("correction exp(c):", dict(zip(kn, np.round(np.exp(c), 3)))); print("its error:", np.round(np.sqrt(np.diag(C)), 3))
    q = np.log(np.exp(lm(d.M1, c)) + np.exp(lm(d.M2, c))) - np.log(d.m); print("total-mass residual: median %.3f robust scatter %.3f" % (np.median(q), 1.4826 * np.median(np.abs(q - np.median(q)))))
    for a, b in ((1.5, 6), (6, 9), (9, 11), (11, 15.5)): z = q[(d.M1 >= a) & (d.M1 < b)]; print("  M_G1 %g-%g n %d median %.3f +- %.3f" % (a, b, len(z), np.median(z), 1.25 * z.std() / np.sqrt(len(z))))
    print("mass at M_G", {x: round(float(mass(x)), 3) for x in (3, 4.4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14)})
