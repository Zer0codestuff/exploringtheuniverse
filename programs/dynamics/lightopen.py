"""Shares of dark companions with lightfam.py. check: quiet stars, injections, ordinary white dwarfs | open: GAMS and my own heavy ones"""
import sys, joblib, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]; import lightfam as F, ids; from sklearn.neighbors import KNeighborsRegressor, NearestNeighbors
O = F.O; Z = joblib.load(O + f"zero{F.VT}.joblib"); g = np.random.default_rng(6)
def gams():
    d = ids.chk(pd.read_parquet(O + "gams.parquet")); s = pd.read_csv(O + "gams_ptr05.csv", usecols=["source_id", "amrf", "sigma_amrf", "gamma"]); d = d.drop(columns="amrf").merge(s, on="source_id"); d["A"] = d.gamma; d["sA"] = d.gamma * np.hypot(.04, d.sigma_amrf / d.amrf); d["M1"] = d.m1; d["plx"] = d.parallax_corrected; d["P"] = d.period / 365.25; d["e"] = d.eccentricity; return d
def mine():
    d = ids.chk(pd.read_parquet(O + "orb.parquet")); d["sA"] = d.A * np.hypot(.04, (1 - d.Amin / d.A) / 2); d["plx"] = d.plxo; return d
def usable(d): m, e = F.clean(d); return np.isfinite(m[:, :3]).all(1) & (np.isfinite(m[:, 5]) | np.isfinite(m[:, 6])) & d.azero_gspphot.notna().values & d.mh_gspphot.notna().values
def fam(d): return F.family(d, Z, d.A.values, d.sA.values, d.plx.values, d.M1.values)
def exc(d): m, e = F.clean(d); return Z.res(m, d.plx.values, d)
def mean(r): r = r[np.isfinite(r)]; r = np.clip(r, np.median(r) - .3, np.median(r) + .3); return r.mean(), r.std() / max(len(r), 1)**.5
def line(nm, d, T, n=300, fam_=(0, 1, 2, 3)):
    r = exc(d); f, b, p = F.share(T, n=n, fam=fam_); lo, hi = np.percentile(b[:, 0], [2.5, 97.5]); a = " ".join("%s %+.3f +- %.3f" % (k, *mean(r[:, i])) for i, k in ((0, "J"), (2, "Ks"), (3, "W1"))); print(f"{nm:46s} {len(d):5d} | {a} | dark {f[0]:.2f} ({lo:.2f} to {hi:.2f}), dwarf {f[1]:.2f}, pair {f[2]:.2f}, wd+dwarf {f[3]:.2f}", flush=True); return p
def match(h, q, k=1):
    """quiet stars like the hosts h in colour, M_G, distance"""
    X = lambda d, p: np.c_[(d.phot_bp_mean_mag - d.phot_rp_mean_mag) / .05, (d.phot_g_mean_mag + 5 * np.log10(p) - 10) / .3, np.log(p) / .3]; i = NearestNeighbors(n_neighbors=k).fit(X(q, q.parallax.values)).kneighbors(X(h, h.plx.values))[1]; return q.iloc[i.ravel()].reset_index(drop=True)
def fake(h, q, dark, mr=(.3, .6)):
    """matched quiet stars with the pull of a dark companion (dark=True, the masses of h) or with a white dwarf + dwarf whose light is added"""
    t = match(h, q); t["plx"] = t.parallax; import mlr; M1 = mlr.mass((t.phot_g_mean_mag + 5 * np.log10(t.plx) - 10 - .83 * t.azero_gspphot.clip(0)).values)
    if dark: t["M1"] = M1; t["A"] = F.Apull(M1, h.m2.values, 0.) * (1 + .04 * g.standard_normal(len(t)))
    else:
        r = np.minimum(g.uniform(*mr, len(t)), .9 * M1); w = np.clip(g.normal(.62, .06, len(t)), .5, 1.1); l = 10**(-.4 * F.absmag(r)[:, 0]) / 10**(-.4 * (t.phot_g_mean_mag.values + 5 * np.log10(t.plx.values) - 10 - .83 * t.azero_gspphot.clip(0).values)); t["A"] = F.Apull(M1, r + w, l) * (1 + .04 * g.standard_normal(len(t))); t = F.add_light(t, r, t.plx.values); t["M1"] = mlr.mass((t.phot_g_mean_mag + 5 * np.log10(t.plx) - 10 - .83 * t.azero_gspphot.clip(0)).values)
    t["sA"] = .04 * t.A; return t
if __name__ == "__main__":
    import os; G, M = gams(), mine(); G = G[usable(G)].reset_index(drop=True); M = M[usable(M)].reset_index(drop=True); q = pd.read_parquet(O + "quiet_test.parquet"); q["plx"] = q.parallax; q = q[usable(q)].reset_index(drop=True); print("usable: GAMS", len(G), "heavy", (G.m2 >= .9).sum(), "| mine", len(M), "| quiet test", len(q))
    if sys.argv[1] == "check":
        h = pd.concat([G[G.m2 >= .9]] * 3, ignore_index=True); a = fake(h, q, True); b = fake(h, q, False); Ta, Tb = fam(a), fam(b); line("quiet stars like the GAMS heavy hosts, dark", a, Ta); line("  + white dwarf + dwarf of 0.3 to 0.6", b, Tb); n = len(h) // 2; c = pd.concat([a[:n], b[:n]]); line("  half and half", c, np.r_[Ta[:n], Tb[:n]]); from tiorb import m2dark; print("   masses 'if dark' of the injected pairs: 5/50/95%", np.percentile([m2dark(x, y) for x, y in zip(b.A[:400], b.M1[:400])], [5, 50, 95]).round(2))
        c = fake(h, q, False, (.12, .3)); line("  + white dwarf + dwarf of 0.12 to 0.3", c, fam(c)); x = G[G.m2.between(.55, .7)]; line("GAMS ordinary white dwarfs 0.55 to 0.70", x, fam(x)); k = x[x.m1 > .6]; line("   with hosts above 0.6 Msun", k, fam(k)); x = M[M.dark & M.m2.between(.55, .7)]; line("my ordinary white dwarfs 0.55 to 0.70", x, fam(x))
    if sys.argv[1] == "open":
        BINS = ((.7, .8), (.8, .9), (.9, 1.), (1., 1.1), (1.1, 1.2), (1.2, 1.4), (1.4, 2.5), (2.5, 50))
        for nm, D in (("GAMS", G), ("mine, called dark", M[M.dark & M.P.between(3, 30)].reset_index(drop=True))):
            T = fam(D); D["pdark"] = np.nan; D["LR"] = T[:, 0] - T[:, 1:4].max(1); print("==", nm)
            for lo, hi in BINS:
                k = D.m2.between(lo, hi).values
                if k.sum() < 4: continue
                D.loc[k, "pdark"] = line(f"{nm} {lo} to {hi}", D[k], T[k])
                if k.sum() > 25 and nm == "GAMS": h = pd.concat([D[k]] * (1 + 300 // k.sum()), ignore_index=True); a, b = fake(h, q, True), fake(h, q, False, (.3, .6)); print("      calibration: all dark -> %.2f, all white dwarf + dwarf -> %.2f; one half each %.2f" % (F.share(fam(a), n=0)[0][0], F.share(fam(b), n=0)[0][0], F.share(np.r_[fam(a)[::2], fam(b)[1::2]], n=0)[0][0]))
                x = D[k]; print("      median e: dark (p > 0.8) %.2f (%d), not dark (p < 0.2) %.2f (%d)" % (x.e[x.pdark > .8].median(), (x.pdark > .8).sum(), x.e[x.pdark < .2].median(), (x.pdark < .2).sum()))
            T = pd.DataFrame(T, columns=["L0", "Ls", "Lp", "Lw", "rs", "rp", "rw"]); r = exc(D); D = pd.concat([D, T], axis=1); [D.__setitem__("x" + n, r[:, i]) for i, n in enumerate(("J", "H", "K", "W1", "W2"))]; D.to_parquet(O + ("gams" if nm == "GAMS" else "mine") + f"_open{F.VT}.parquet")
