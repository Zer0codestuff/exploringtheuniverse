"""K-band excess of the FGK stars with fitted orbits against single stars of the same BP-RP: separates white dwarf companions (no excess) from hidden red dwarfs or pairs of them."""
import sys, numpy as np, pandas as pd
sys.path[:0] = ["programs/dynamics", "."]
import dcmock as M, mlr
from sklearn.neighbors import KNeighborsRegressor
def excess():
    s = M.fgk(); t = pd.read_parquet("data/dynamics/vol/tmass.parquet"); t = t[(t.ph_qual.str[2] == "A") & (t.ph_qual.str[0] == "A") & (t.sep < 1) & (t.k_m > 4)]; s = s.merge(t[["source_id", "j_m", "h_m", "k_m"]], on="source_id"); s = s[s.bp_rp.notna()]
    s["GK"] = s.phot_g_mean_mag - s.k_m; s["GJ"] = s.phot_g_mean_mag - s.j_m; c = s[(s.sg < 5) & (s.ruwe < 1.2) & (s.ipd_frac_multi_peak < 3)]
    X = lambda d: np.c_[d.bp_rp / .02, d.MG / .25]
    for a in ("GK", "GJ"): k = KNeighborsRegressor(60).fit(X(c), c[a]); s["d" + a] = s[a] - k.predict(X(s))
    # height above the main sequence at fixed colour (single stars: 0)
    return s, c
def mixer():
    """median G, BP, RP, J, K absolute magnitudes of single dwarfs against mass, from the 100 pc sample itself (all colours, M_G 3 to 12)"""
    s = pd.read_parquet("data/dynamics/vol/sum.parquet"); import glob; v = pd.concat(pd.read_parquet(f) for f in glob.glob("data/dynamics/vol/vol_*_*.parquet")).drop_duplicates("source_id"); t = pd.read_parquet("data/dynamics/vol/tmass.parquet"); s = s.merge(v[["source_id", "bp_rp", "phot_g_mean_mag", "ruwe"]], on="source_id").merge(t[["source_id", "k_m"]], on="source_id"); s = s[(s.sg < 5) & (s.ruwe < 1.3)]; s["MG"] = s.phot_g_mean_mag + 5 * np.log10(s.parallax / 100); x = np.arange(3, 12.6, .3); m = [s[(np.abs(s.MG - g) < .25) & s.bp_rp.between(*np.nanpercentile(s.bp_rp[np.abs(s.MG - g) < .25], [5, 95]))] for g in x]; return x, np.array([k.bp_rp.median() for k in m]), np.array([(k.phot_g_mean_mag - k.k_m).median() for k in m])
def grp(bprp):  # G - RP against BP - RP for dwarfs (DR3 photometric relations are not needed: linear interpolation of the main sequence)
    return np.interp(bprp, [.5, .82, 1.2, 1.6, 2., 2.5, 3., 3.5], [.33, .49, .69, .86, .99, 1.13, 1.25, 1.35])
def expect(M1, M2s, X):
    """shift of G-K at the blended BP-RP (what dGK measures) and light ratio in G for companions of masses M2s added to M1"""
    x, c, gk = X; F = np.zeros(4)
    for m in (M1, *M2s): g = float(M.LG(m)); bc = np.interp(g, x, c); rp = g - grp(bc); F += 10 ** (-.4 * np.array([g, rp + bc, rp, g - np.interp(g, x, gk)]))
    G, BP, RP, K = -2.5 * np.log10(F); g1 = float(M.LG(M1)); o = np.argsort(c); return (G - K) - np.interp(BP - RP, c[o], gk[o]), F[0] / 10 ** (-.4 * g1) - 1
if __name__ == "__main__":
    s, c = excess(); r = lambda x: 1.4826 * np.median(np.abs(x - np.median(x))); q = s[s.source_id.isin(c.source_id)]; print("controls", len(q), "dGK scatter", r(q.dGK).round(3), "mean", q.dGK.median().round(4))
    f = pd.read_parquet("data/dynamics/vol/fgkfit.parquet"); g = f.merge(s[["source_id", "dGK", "dGJ", "GK", "ruwe"]], on="source_id"); ok = (g.jit < .5) & (g.e < .93) & (g.n >= 25) & (g.red < 2) & (g.Amin / g.A > .8) & g.P.between(3, 50); g = g[ok]; g["lim"] = 0.
    for lo, hi in ((0, .1), (.1, .2), (.2, .3), (.3, .35), (.35, .4), (.4, .45), (.45, .5), (.5, .6), (.6, .9)): x = g[g.A.between(lo, hi)]; print(f"A {lo}-{hi} n {len(x)} dGK median {x.dGK.median():.3f} +- {r(x.dGK)*1.25/np.sqrt(len(x)):.3f} 16/84 {np.percentile(x.dGK,[16,84]).round(3)} M1 {x.M1.median():.2f}")
    X = mixer(); print("main sequence", [tuple(np.round(z, 2)) for z in zip(*X)][::4]); A = lambda M1, M2s, l: (sum(M2s) / (M1 + sum(M2s)) - l / (1 + l)) * (M1 + sum(M2s)) ** (1 / 3)
    for M1 in (.7, .9, 1.1):
        print("M1", M1)
        for n, L in (("single", [[q] for q in (.2, .3, .4, .5, .6, .7)]), ("pair", [[q, q] for q in (.15, .2, .3, .4, .5, .6)]), ("pair 2:1", [[q, q / 2] for q in (.3, .4, .5, .6)])): print("  ", n, [(round(sum(z), 2), "A %.2f" % A(M1, z, expect(M1, z, X)[1]), "dGK %.3f" % expect(M1, z, X)[0]) for z in L if max(z) < M1])
