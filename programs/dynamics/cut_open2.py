"""Goal K, second samples, rule written before they are opened.
A: red dwarf hosts 0.30 to 0.48 with S38 10 to 20 (new stars; the opened sample has S38 > 20). Same windows, blue cut, matrix and statistic.
B: K dwarf hosts, M_G 6.2 to 8.2, significance 20 to 40 (the exploratory count had > 40), S38 > 15, e < 0.1. Here pairs of red dwarfs can fake the pull, so the light test (lightfam, version B) decides, calibrated with made-up companions on quiet K dwarfs."""
import sys; import cut_open as O; from cut_open import *; import lightfam as F, mlr
def prep(x):
    m, e = F.clean(x.assign(azero_gspphot=0.)); x = x.copy(); x["azero_gspphot"] = 0.; x["blue"] = blue(p, m, x.parallax.values); x["MK"] = m[:, 5] + 5 * np.log10(x.parallax) - 10; x["MG"] = x.phot_g_mean_mag + 5 * np.log10(x.parallax) - 10; x["Py"] = x.period / YR; x["sa"] = x.a0 / x.significance
    k = np.isfinite(m[:, :6]).all(1) & (e[:, 2] < .06) & (x.parallax / x.parallax_error > PL) & x.Py.between(.3, 5.5) & (x.period_error / x.period < .05) & x.solution_type.isin(["Orbital", "AstroSpectroSB1"]); return x[k]
s = pd.read_parquet(D + "md_second.parquet"); r = pd.concat([s, pd.read_parquet(D + "md_hosts.parquet")]).drop_duplicates("source_id"); r = prep(r)
if "A" in sys.argv:
    a = r[r.MK.between(4.6, 9)].copy(); a["m1"] = mann(a.MK); a = a[a.m1.between(.30, .48)]; a["S"] = s38(a); a = a[a.S.between(10, 20)]; a = C.add_m2(a); a["wl"] = wlow(a.m1); print("A: hosts", len(a), "selection of significance", a.significance.min().round(1)); O.table("second, S38 10 to 20", a); O.table("  S38 14 to 20", a[a.S > 14]); O.table("  e < 0.1", a[a.eccentricity < .1]); a.to_parquet(D + "open2a.parquet")
    b = a[(a.blue > -.1)]; print("counts per 0.02 from 0.28", np.histogram(b.m2[b.m2 > b.wl], np.arange(.28, .80, .02))[0].tolist())
if "B" in sys.argv:
    W1 = (.35, .47); Z = joblib.load("data/dynamics/light/zero_B.joblib"); h = r[r.MG.between(6.2, 8.2) & r.significance.between(20, 40) & (r.eccentricity < .1)].copy(); h["m1"] = mlr.mass(h.MG.values); h["S"] = s38(h); h = C.add_m2(h[h.S > 15]); q = pd.read_parquet("data/dynamics/light/quiet_test.parquet"); q["MG"] = q.phot_g_mean_mag + 5 * np.log10(q.parallax) - 10; m, e = F.clean(q); q = q[q.MG.between(6.2, 8.2) & np.isfinite(m[:, :6]).all(1)].reset_index(drop=True); M = mlr.mass(q.MG.values); print("B: hosts", len(h), "quiet K dwarfs", len(q)); cal, L = {}, {}
    for nm, (lo, hi) in (("cut", W1), ("normal", NOR)):
        j = []
        for x in M: l = (10**(-.4 * F.absmag(F.PA)[:, 0]) + 10**(-.4 * F.absmag(F.PB)[:, 0])) / 10**(-.4 * np.interp(x, F.MS, F.TS[:, 0])); u = F.Apull(x, F.PA + F.PB, l); j.append(np.flatnonzero((u > A(lo, x)) & (u < A(hi, x)) & (F.PA < x)))
        ok = np.array([len(x) > 0 for x in j]); x = q[ok].reset_index(drop=True); M1 = M[ok]; c = np.array([g.choice(v) for v in j if len(v)]); y = F.add_light(x, [F.PA[c], F.PB[c]], x.parallax.values); l = ((10**(-.4 * F.absmag(F.PA[c])[:, 0]) + 10**(-.4 * F.absmag(F.PB[c])[:, 0])) / 10**(-.4 * x.MG)).values; ap = F.Apull(M1, F.PA[c] + F.PB[c], l); md = wdmass(len(x), g, "normal") if nm == "normal" else g.uniform(*W1, len(x)); fa = lambda X, u: F.family(X, Z, u * (1 + .04 * g.normal(size=len(X))), .05 * np.abs(u), X.parallax.values, mlr.mass((X.phot_g_mean_mag + 5 * np.log10(X.parallax) - 10).values)); T0, T1 = fa(x, A(md, M1)), fa(y, ap); X, Y = [], []
        for f in np.linspace(0, 1, 11):
            for _ in range(6): n = 150; i, k = g.integers(0, len(T0), int(n * f)), g.integers(0, len(T1), n - int(n * f)); Y.append(F.share(np.r_[T0[i], T1[k]], n=0)[0][0]); X.append(f)
        cal[nm] = np.polyfit(X, Y, 2)[::-1]; print(nm, "light test: true 0, 0.25, 0.5, 0.75, 1 found as", [round(float(np.polyval(np.polyfit(X, Y, 2), v)), 2) for v in (0, .25, .5, .75, 1)])
    gr = np.linspace(0, 1, 201); inv = lambda nm, v: float(np.interp(v, np.maximum.accumulate(np.polyval(cal[nm][::-1], gr)), gr))
    z = h.sample(100000, replace=True, random_state=1); LK = np.array([[((m2 > lo) & (m2 < hi)).mean() for lo, hi in (W1, NOR)] for m2 in (observe(z, g.uniform(*W1, len(z)), g, .04)[0], observe(z, wdmass(len(z), g), g, .04)[0])]).T; print("window matrix", LK.round(3).tolist())
    for P in BINS + ((.3, 5.5),):
        x = h[h.Py.between(*P)]; T = {}
        for nm, w in (("cut", W1), ("normal", NOR)): u = x[x.m2.between(*w)]; T[nm] = F.family(u, Z, u.A.values, u.eA.values, u.parallax.values, u.m1.values) if len(u) else np.zeros((0, 7))
        B = []
        for b in range(201):
            N = []
            for nm in ("cut", "normal"): t = T[nm]; t = t[g.integers(0, len(t), g.poisson(len(t)))] if b else t; N.append(len(t) * inv(nm, F.share(t, n=0)[0][0]) if len(t) > 2 else 0.)
            t = np.linalg.solve(LK, N); B.append((N[0], N[1], max(t[0], 0) / max(max(t[0], 0) + t[1], 1e-9)))
        B = np.array(B); print(f"B, P {P}: in window {len(T['cut'])} / {len(T['normal'])}, dark {B[0,0]:.0f} / {B[0,1]:.0f}, share {B[0,2]:.3f} (95% {np.percentile(B[1:,2],2.5):.3f} to {np.percentile(B[1:,2],97.5):.3f})", flush=True)
