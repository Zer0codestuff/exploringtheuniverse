"""Round 5 goal 1 (a): how far out is a black hole beside each member excluded? hylim.py
For distance a (semi-major axis) and mass M: random orbits (thermal eccentricity, random phase and direction) are compared with
(1) the pull measured by Gaia (quiet stars: preset limit 4 sigma and 0.05 mas/yr2; accelerating stars: 1.5 times the measured pull; stars with an orbit solution: not used),
(2) the proper motion difference Hipparcos-Gaia (Brandt 2021), quiet stars 4 sigma, others 1.5 times the measured one,
(3) the velocity offset from the cluster motion (3 sigma; 0.5 km/s on the sky, 1 km/s for doubles; radial velocity hypot(0.5, 2 errors), doubles hypot(5, 2 errors)).
An orbit that passes all tests is 'allowed'. Limit = largest a below which at most 5 percent of the orbits are allowed."""
import sys, os, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src"]; import hyget as H, hybh as Y
G2, K = 4 * np.pi ** 2, 4.740470463; AG = np.geomspace(3, 10000, 60); MB = np.array([.15, .4, .7, 1.2, 2.]); LP = (3., 1.)      # log10 period (yr): peak 1,000 yr, width 1 dex (Torniamenti+ 2023, read off by me)
def orbits(M, m1, n=1500, seed=1):
    g = np.random.default_rng(seed); s = (len(AG), n); a = AG[:, None] * np.ones(s); e = np.sqrt(g.uniform(0, .97, s)); M0 = g.uniform(0, 2 * np.pi, s); Mt = M + m1; w = 2 * np.pi * np.sqrt(Mt / a ** 3); u = g.normal(size=s + (3,)); u /= np.linalg.norm(u, axis=-1)[..., None]; q = np.cross(u, g.normal(size=s + (3,))); q /= np.linalg.norm(q, axis=-1)[..., None]; b = np.sqrt(1 - e * e); f = M / Mt
    def at(t):
        m = M0 + w * t; E = m + e * np.sin(m)
        for _ in range(60): E -= (E - e * np.sin(E) - m) / (1 - e * np.cos(E))
        r = a * (1 - e * np.cos(E)); return f * ((a * (np.cos(E) - e))[..., None] * u + (a * b * np.sin(E))[..., None] * q), f * ((-a * a * w / r * np.sin(E))[..., None] * u + (a * a * w / r * b * np.cos(E))[..., None] * q), r
    x, v, r = at(0.); x0 = at(-24.75)[0]; pull = np.linalg.norm(G2 * Mt * x[..., :2] / r[..., None] ** 3, axis=-1); hg = np.linalg.norm(v[..., :2] - (x - x0)[..., :2] / 24.75, axis=-1); return pull.astype("f4"), hg.astype("f4"), (v * K).astype("f4")      # AU/yr2, AU/yr, km/s
def hgca():
    f = "data/clusters/r5/hgca/hy.tsv"; L = [l.rstrip("\n").split("\t") for l in open(f) if not l.startswith("#") and l.strip()]; h = pd.DataFrame(L[3:], columns=L[0]); c = ["RA_ICRS", "DE_ICRS", "plx", "e_plx", "pmRA", "pmDE", "e_pmRA", "e_pmDE", "pmRAhg", "pmDEhg", "e_pmRAhg", "e_pmDEhg", "chi2", "RV", "e_RV"]; h[c] = h[c].apply(pd.to_numeric, errors="coerce"); h["source_id"] = pd.to_numeric(h.Gaia).astype("int64"); h["HIP"] = pd.to_numeric(h.HIP)
    h["dmu"] = np.hypot(h.pmRA - h.pmRAhg, h.pmDE - h.pmDEhg); h["edmu"] = np.sqrt((h.e_pmRA ** 2 + h.e_pmRAhg ** 2 + h.e_pmDE ** 2 + h.e_pmDEhg ** 2) / 2); return h
def members(rmax=12.):
    d = Y.table(); m = d[(d.dv < 3) & (d.r < rmax)].copy(); m["src"] = "store"
    if os.environ.get("CL", "hyades") != "hyades": m["dmu"] = m["edmu"] = m["chi2"] = np.nan; return m
    h = hgca(); m = m.merge(h[["source_id", "HIP", "dmu", "edmu", "chi2"]], on="source_id", how="left"); b = h[~h.source_id.isin(d.source_id)].copy(); b = b.rename(columns=dict(RA_ICRS="ra0", DE_ICRS="dec0")); b = b[b.plx > 11]; b["pmra"], b["pmdec"] = b.pmRAhg, b.pmDEhg; b = H.add(b); b = b[(b.dv < 3) & (b.r < rmax)]; b["radial_velocity"], b["radial_velocity_error"] = b.RV, b.e_RV; b["drv"] = b.RV - b.rvexp; b["src"] = "bright"; b["m1"] = 2.; b["acc"] = False; return pd.concat([m, b], ignore_index=True)
def allowed(z, T):
    pull, hg, v = T; ok = np.ones(pull.shape, bool); orb = isinstance(z.solution_type, str); dbl = orb or bool(z.acc) or (z.chi2 > 16)
    if z.src == "store" and not orb: ok &= pull * z.plx < (1.5 * z.pull if z.acc else max(.05, 4 * z.pull / max(z.spull, 1e-9) if np.isfinite(z.spull) else .05))
    if np.isfinite(z.dmu): ok &= hg * z.plx < (1.5 * z.dmu if z.chi2 > 16 else 4 * z.edmu)
    s = 1. if dbl else .5; p = np.random.default_rng(int(z.source_id % 2 ** 31)).uniform(0, 2 * np.pi); ok &= (np.abs(v[..., 0] - z.vE) < 3 * s) & (np.abs(v[..., 1] - z.vN) < 3 * s)
    if np.isfinite(z.drv) and np.isfinite(z.radial_velocity_error): ok &= np.abs(v[..., 2] - z.drv) < 3 * np.hypot(5. if dbl else .5, 2 * z.radial_velocity_error) if abs(z.drv) < 3 * np.hypot(5. if dbl else .5, 2 * z.radial_velocity_error) else True
    return ok.mean(1)
def prior(M, m1): lp = np.log10(np.sqrt(AG ** 3 / (M + m1))); w = np.exp(-.5 * ((lp - LP[0]) / LP[1]) ** 2); return w / w.sum()
if __name__ == "__main__":
    m = members(); print(Y.D, "members", len(m), m.src.value_counts().to_dict(), "with Hipparcos", np.isfinite(m.dmu).sum(), "orbit", m.solution_type.notna().sum(), "accelerating", m.acc.astype(bool).sum()); O = m[["source_id", "g", "r", "plx", "m1", "dv", "drv", "pull", "acc", "solution_type", "dmu", "edmu", "chi2", "src", "ra0", "dec0"]].copy()
    if np.isfinite(m.dmu).any(): x = m[(m.chi2 > 16) & ~m.acc.astype(bool) & m.solution_type.isna()]; print("Hipparcos-Gaia signals without a Gaia pull or orbit:", len(x), "of", np.isfinite(m.dmu).sum()); print(x[["source_id", "HIP", "g", "r", "dv", "drv", "dmu", "edmu", "chi2", "src"]].round(3).to_string())
    for M in (5., 10., 20.):
        T = {b: orbits(M, b) for b in MB}; P = np.array([allowed(z, T[MB[np.argmin(abs(np.log(MB / z.m1)))]]) for z in m.itertuples()]); bad = P > .05; O[f"a{M:.0f}"] = [AG[b.argmax()] if b.any() else AG[-1] for b in bad]; W = np.array([prior(M, z) for z in m.m1]); O[f"C{M:.0f}"] = (W * (1 - P)).sum(1); np.save(Y.D + f"hyallow{M:.0f}.npy", P)
        l = O[f"a{M:.0f}"]; print(f"M {M:.0f}: limit AU quantiles 5/25/50/75/95", np.percentile(l, [5, 25, 50, 75, 95]).round(0), "nearest open", np.sort(l.values)[:6].round(0), "| share of pairs excluded: mean", O[f"C{M:.0f}"].mean().round(3), {k: O[f"C{M:.0f}"][(m.dv < 3) & s].mean().round(3) for k, s in dict(quiet=~m.acc.astype(bool) & m.solution_type.isna(), acc=m.acc.astype(bool), orbit=m.solution_type.notna(), hip=np.isfinite(m.dmu)).items()})
    O.to_parquet(Y.D + "hylim.parquet")
