"""Goal 1: tests of the written predictions, birth estimates, and what separates M71 from the other globulars."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import ocrate as R, ocfit as Q, compare as C, gctab as gt; from scipy.stats import poisson
f = lambda x: "%.2f (68%% %.2f to %.2f, 95%% %.2f to %.2f)" % x
o = pd.read_parquet(R.O + "ocfit.parquet"); g, rf = Q.gc(); o = o[(o.ec > 0) & (o.ef > 0)].copy()
# initial masses: open clusters Lamers+ 2005 (gamma 0.62, t0 3.3 Myr, solar neighbourhood); globulars Baumgardt; birth density Marks & Kroupa 2012: log rho = 0.61 log Mecl + 2.08
t = o.age.fillna(1) * 1e3; mu = 1 - 10 ** (np.maximum(np.log10(t * 1e6) - 7, 0) ** .255 - 1.805); o["mini"] = ((o.mass ** .62 + .62 * t / 3.3) / mu ** .62) ** (1 / .62); g["mini"] = 10 ** g.name.map(gt.load().set_index("name").lMini)
for z in (o, g): z["rhob"] = 10 ** (.61 * np.log10(z.mini) + 2.08); z["x"] = z.rho / .5 * z.age.fillna(1) * 1e9                                        # crude n t, 0.5 Msun per star
def gr(z):
    k, b, e = z.kc.sum(), z.bc.sum(), z.ec.sum() * rf; x = np.linspace(0, 4, 4001); L = poisson.logpmf(k, x * e + b); L -= L.max(); return x[L.argmax()], *x[L > -.5][[0, -1]], *x[L > -1.92][[0, -1]]
print("open clusters by initial mass, and globulars")
for lo, hi in ((0, 1e3), (1e3, 1e4), (1e4, 3e4), (3e4, 6e4), (6e4, 1e5), (1e5, 1e7)):
    z = o[o.mini.between(lo, hi)]; print(f"  open Mini {lo:g} {hi:g} n {len(z)} stars {z.n.sum()} found {z.kc.sum()}", f(Q.comb(z)) if len(z) else "", "birth rho %.0f to %.0f" % tuple(10 ** (.61 * np.log10(np.maximum([lo, hi], 1)) + 2.08)))
for lo, hi in ((0, 2e5), (2e5, 3e5), (3e5, 5e5), (5e5, 1e6), (1e6, 1e8)): z = g[g.mini.between(lo, hi)]; print(f"  globular Mini {lo:g} {hi:g} n {len(z)} exp {z.ec.sum()*rf:.1f} found {z.kc.sum()}", "%.2f (68%% %.2f to %.2f, 95%% %.2f to %.2f)" % gr(z) if len(z) else "", list(z[z.ec * rf > 2].name))
print("top open clusters"); z = o[o.vesc > 5]; print(z[["name", "cls", "n", "kc", "ec", "kf", "ef", "vesc", "mass", "mini", "age"]].round(2).to_string()); print("vesc > 5", f(Q.comb(z))); z = o[o.mass > 1e4]; print("mass > 1e4", f(Q.comb(z)), "stars", z.n.sum())
z = o[(o.age > 1.) & (o.mass > 3000)]; print("age > 1 Gyr, mass > 3000", f(Q.comb(z)), z.n.sum(), "giants only", f(Q.comb(z[z.cls == "giant"])), z[z.cls == "giant"].n.sum())
d30 = g[g.rho.between(3, 60)]; o30 = o[o.rho.between(3, 60)]; print("SAME DENSITY 3 to 60: open", f(Q.comb(o30)), o30.n.sum(), "globular %.2f (68%% %.2f to %.2f, 95%% %.2f to %.2f)" % gr(d30), "found", d30.kc.sum(), "expected %.1f" % (d30.ec.sum() * rf), "without M71 found %d expected %.1f" % (lambda z: (z.kc.sum(), z.ec.sum() * rf))(d30[d30.name != "NGC_6838"]), "median rho", o30.rho.median(), d30.rho.median())
print("low escape speed (< 12) without M71:", (lambda z: (z.kc.sum(), round(z.ec.sum() * rf, 1), poisson.cdf(z.kc.sum(), z.ec.sum() * rf)))(g[(g.vesc < 12) & (g.name != "NGC_6838")]))
c, _ = C.load(); m = c[(c.cluster == "NGC_6838") & (c.kind == "data")]; print([x for x in m.columns][:80]); k = [x for x in ("source_id", "phot_g_mean_mag", "bp_rp", "rrh", "radial_velocity", "radial_velocity_error", "parallax", "parallax_error", "dpm", "P", "A", "T7", "To") if x in m]; print(m[m.det][k].to_string())
rv = m[m.radial_velocity.notna()] if "radial_velocity" in m else m; print("M71 RV known", len(rv), "median", rv.radial_velocity.median() if "radial_velocity" in m else "")
# metallicity
t = pd.read_csv("data/clusters/feh.csv").set_index("name") if __import__("os").path.exists("data/clusters/feh.csv") else None
