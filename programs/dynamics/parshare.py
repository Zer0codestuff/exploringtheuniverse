"""Goal G: which companions are white dwarfs: light test on the DR4 orbits around hosts of M_G 3.2 to 6.3 within 200 pc -> p(dark) per orbit, shares per period bin, checks with injected light. python parshare.py [A|B]"""
import sys, os; os.environ["FEAT"] = sys.argv[1] if len(sys.argv) > 1 else "A"; sys.path.insert(0, "nodes/light-test-dark-companions-dr4/lib"); import numpy as np, pandas as pd, lightfam as F; from scipy.spatial import cKDTree
D = "data/dynamics/par/"; V = os.environ["FEAT"]; g = np.random.default_rng(6); m2d = lambda A, M1: np.array([np.interp(a, X / (X + m)**(2 / 3), X) for a, m in zip(A, M1)]); X = np.geomspace(.01, 30, 3000)
def prep(d): d = d.copy(); d["azero_gspphot"] = 0.; d["mh_gspphot"] = d.mh_gspphot.fillna(-.1); d["plx"] = d.parallax; return d      # within 200 pc: extinction set to zero for all, quiet stars and hosts alike
def usable(d): m, e = F.clean(d); return np.isfinite(m[:, :3]).all(1) & np.isfinite(m[:, 5]) & (np.isfinite(m[:, 3:]).sum(1) >= 2)
q = prep(pd.read_parquet(D + "quiet_light.parquet")); q["MG"] = q.phot_g_mean_mag + 5 * np.log10(q.plx) - 10; q = q[usable(q) & q.ipd_frac_multi_peak.fillna(0).lt(3)].sample(frac=1, random_state=4).reset_index(drop=True); n = int(.75 * len(q)); Z = F.Zero(q[:n]); q = q[n:].reset_index(drop=True); print("quiet", n, "scatter G - J H K W1 W2", np.sqrt(np.diag(Z.C)).round(3))
c = prep(pd.read_parquet(D + "cand_light.parquet")); c["MG"] = c.phot_g_mean_mag + 5 * np.log10(c.plx) - 10; print("candidates", len(c), "usable", usable(c).sum()); c = c[c.source_id.isin(pd.read_parquet(D + "hosts_ms.parquet").source_id)]; c["usable"] = usable(c); us = c.usable[c.m2.between(.45, 1.1) & c.M1.between(.8, 1.25)].mean(); print("on the main sequence", len(c), "usable share", round(us, 3))
c["sA"] = c.A * np.hypot(.04, np.minimum(c.semi_major_axis_error.astype(float).fillna(c.a0 / c.significance) / c.a0, .5)); mg3 = lambda d: np.c_[(d.phot_bp_mean_mag - d.phot_rp_mean_mag) / .05, d.MG / .3, np.log(d.plx) / .3]; T = cKDTree(mg3(q))
def fam(d): return F.family(d, Z, d.A.values, d.sA.values, d.plx.values, d.M1.values)
def K(d): m, e = F.clean(d); r = Z.res(m, d.plx.values, d)[:, 2]; r = r[np.isfinite(r)]; md = np.median(r); r = np.clip(r, md - .3, md + .3); return r.mean(), r.std() / len(r)**.5
def fake(h, kind):
    t = q.iloc[T.query(mg3(h))[1]].reset_index(drop=True); M1 = F.mlr.mass(t.MG.values); w = h.m2.values
    if kind == "dark": A = F.Apull(M1, w, 0.)
    else:
        r = np.minimum(w, .97 * M1) if kind == "dwarf" else None
        if kind == "dwarf": rr = r; mm = r
        else: rr = [w * .55, w * .45]; mm = w
        l = sum(10**(-.4 * (F.absmag(np.asarray(x))[:, 0] - t.MG.values)) for x in (rr if isinstance(rr, list) else [rr])); A = F.Apull(M1, mm, l); t = F.add_light(t, rr, t.plx.values)
    t["MG"] = t.phot_g_mean_mag + 5 * np.log10(t.plx) - 10; t["M1"] = F.mlr.mass(t.MG.values); t["A"] = A * (1 + .04 * g.standard_normal(len(t))); t["sA"] = .05 * t.A; return t
def line(nm, x, T_, n=200): f, b, p = F.share(T_, n=n); lo, hi = np.percentile(b[:, 0], [2.5, 97.5]); print("  %-42s %5d, Ks light %+.3f +- %.3f, dark %.2f (%.2f to %.2f), dwarf %.2f pair %.2f wd+dwarf %.2f" % (nm, len(x), *K(x), f[0], lo, hi, *f[1:]), flush=True); return p
if __name__ == "__main__":
    u = c[c.usable].reset_index(drop=True); h = u[u.m2.between(.5, .75)]; h = h.iloc[g.choice(len(h), min(400, len(h)), replace=False)].reset_index(drop=True); R = {k: fake(h, k) for k in ("dark", "dwarf", "pair")}; TT = {k: fam(v) for k, v in R.items()}
    for k in R: line("injected: " + k, R[k], TT[k], 60)
    s = {"dark": .2, "dwarf": .5, "pair": .3}; ix = {k: g.choice(len(h), int(v * len(h)), replace=False) for k, v in s.items()}; mix = pd.concat([R[k].iloc[ix[k]] for k in R]); Tm = np.concatenate([TT[k][ix[k]] for k in R]); pm = line("mix 20% dark, 50% dwarf, 30% pair", mix, Tm); t0 = np.repeat(list(R), [len(ix[k]) for k in R]); print("   p > 0.5 of the true dark %.2f, of the others %.3f" % ((pm[t0 == "dark"] > .5).mean(), (pm[t0 != "dark"] > .5).mean()))
    U = fam(u); u["a"] = np.cbrt((u.M1 + u.m2) * u.Py**2); u["p"] = np.nan; EP = [.05, .15, .3, .5, .8, 1.3, 2.1, 3.4, 5.5, 9]; EM = [.4, .5, .6, .7, .85, 1.1, 5]
    print("by mass if dark")
    for lo, hi in zip(EM[:-1], EM[1:]): k = u.m2.between(lo, hi).values; line("m2 %.2f to %.2f" % (lo, hi), u[k], U[k], 60)
    print("by period, m2 0.45 to 1.1")
    for lo, hi in zip(EP[:-1], EP[1:]):
        k = (u.m2.between(.45, 1.1) & u.Py.between(lo, hi)).values; p = line("P %.2f to %.2f yr" % (lo, hi), u[k], U[k], 60); u.loc[k, "p"] = p; e = u.eccentricity[k].values; print("      expected dark %.0f; e below 0.15: %.2f of the dark (p > .7), %.2f of the rest" % (p.sum(), (e[p > .7] < .15).mean(), (e[p < .3] < .15).mean()))
    for j, nm in enumerate(["L0", "Ls", "Lp", "Lw", "rs", "rp", "rw"]): u[nm] = U[:, j]
    u["usable_share"] = us; u.to_parquet(D + f"share_{V}.parquet")
