"""One ejection point or the whole disc? (1) Scatter of the directions of the proper-motion stars against both models. (2) Map of the point that explains all of them best, with bootstrap. (3) Null for the map: disc mocks of the same size."""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics"]
import lmcmodel as M, lmcnear as N
q = pd.read_parquet("data/dynamics/lmc/find.parquet"); q["fld"] = q.field
import astropy.units as u; from astropy.coordinates import SkyCoord
c = SkyCoord(l=q.gl.values * u.deg, b=q.gb.values * u.deg, frame="galactic").icrs; q["ra"], q["dec"] = c.ra.deg, c.dec.deg; q["G"] = q.phot_g_mean_mag
o = M.obs(q[["fld", "source_id", "ra", "dec", "gl", "gb", "ml", "mb", "G", "bp_rp"]].copy()); sel = lambda d: d[d.th.between(4, 14) & (d.ds > 7) & d.v.between(240, 600) & (d.bp_rp < 0)]; L, B = sel(o[o.fld == "lmc"]), sel(o[o.fld == "mir"]); bins = [0, 5, 10, 15, 20, 30, 45, 60, 90, 180]
mod = {k: sel(M.run(k, 400000)) for k in ("mid", "disc")}; hs = lambda d: np.histogram(np.abs(d.phi), bins)[0]; print("|phi| bins", bins); print("LMC  ", hs(L), len(L)); print("mirror", hs(B), len(B))
for k, d in mod.items(): print(k, "share", (hs(d) / len(d)).round(3), "median speed %.0f" % d.v.median(), "| distance from the centre [deg], quartiles", d.th.quantile([.25, .5, .75]).round(1).tolist())
from scipy.optimize import minimize_scalar; bk = hs(B) + .3; S = {k: hs(d) / len(d) for k, d in mod.items()}
def best(h, s): f = lambda n: (n * s + bk - h * np.log(n * s + bk)).sum(); r = minimize_scalar(f, bounds=(0, 300), method="bounded"); return r.x, 2 * r.fun
R = {k: best(hs(L), S[k]) for k in S}; print("fit of directions: centre %.0f stars, disc %.0f stars, chi2(centre) - chi2(disc) = %.1f" % (R["mid"][0], R["disc"][0], R["mid"][1] - R["disc"][1]))
g = np.random.default_rng(0)
for k in S: print("   mocks from", k, "give chi2(centre) - chi2(disc):", np.percentile([best(h, S["mid"])[1] - best(h, S["disc"])[1] for h in (g.poisson(S[k] * R[k][0] + bk) for _ in range(500))], [5, 50, 95]).round(1))
print("speeds of the excess, 120-240-300-400-500-600:", *[np.histogram(d.v[(np.abs(d.phi) < 20)], [240, 300, 400, 500, 600])[0] for d in (L, B)], {k: (np.histogram(d.v[np.abs(d.phi) < 20], [240, 300, 400, 500, 600])[0] / len(d)).round(2) for k, d in mod.items()})
