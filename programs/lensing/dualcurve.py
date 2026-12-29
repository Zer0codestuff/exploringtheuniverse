"""One curve from 60 mas to 1.9 arcsec inside ONE parent list: double quasars (z 1.5 to 3.5, combined G < 20, fainter point > 20% of the light) among quasars of blind spectroscopic surveys.
Close ones from the raw-window census (one Gaia source), wide ones from Gaia's source list (dualwide2.py)."""
import sys; sys.path.insert(0, "nodes/dark-matter-not-billion-sun-black-holes"); import numpy as np, pandas as pd, limit as L; from scipy.stats import poisson, chi2
O = "data/lensing/dual/"; Q = "data/lensing/qso/"; BL = r"^(DR\d+Q?|2QZ|2SLAQ|6QZ|LAMQ\d+|DESEDR)$"; STARS = [714452313448155264, 745165628877679360, 3739781307717340288]      # moving pairs of the census: J0918+3512, J0951+3131, J1328+1252
def rules(d): return (d.amp > .5) & (d.pair > 150) & (d.pair - d.blur > 50) & (d.rchi < 2) & (d.fit_f > .2)
def poi(n): return (chi2.ppf(.16, 2 * n) / 2 if n else 0, chi2.ppf(.84, 2 * n + 2) / 2)
def main():
    S = pd.read_parquet(Q + "S.parquet"); S = S[S.z.between(1.5, 3.5) & (S.G < 20) & S.refn.astype(str).str.match(BL)]; g = pd.concat([pd.read_csv(Q + f) for f in ("img.csv", "img4.csv", "img7.csv")]).drop_duplicates("source_id")
    x = S[S.ipd_gof_harmonic_amplitude > .5].merge(g, on="source_id", suffixes=("_s", "")).rename(columns=dict(f="fit_f")); x["amp"] = x.ipd_gof_harmonic_amplitude; c = x[rules(x) & x.sep.between(60, 480) & ~x.source_id.isin(STARS)]
    w = pd.read_csv(O + "wide_sel.csv"); w = w[w.refn.astype(str).str.match(BL)]; N = len(S) + len(w); print("blind parent", N, "census pairs", c.name.tolist(), c.sep.round(0).tolist())
    inj = pd.read_csv("nodes/dark-matter-not-billion-sun-black-holes/data/injected_pairs.csv"); E = L.Efficiency(inj); inj["ok"] = rules(inj) & ((inj.sep - inj.D).abs() < .2 * inj.D + 20)
    r = w[w.still & w.sep.between(.5, 1.9)]; sh = 10 ** (-.4 * r.dG); sh = (sh / (1 + sh)).values; Gt = np.percentile(S.G, np.arange(5, 100, 10)); mid = np.geomspace(61, 199, 25); eff0 = np.mean([[E(np.array([m]), np.array([s]), np.array([G]))[0] for s in sh for G in Gt] for m in mid]); T = []
    for lo, hi in ((60, 200), (200, 300), (300, 500), (500, 700), (700, 900), (900, 1100), (1100, 1300), (1300, 1500), (1500, 1900)):
        nc = int(((c.sep >= lo) & (c.sep < hi)).sum()); q = w[(w.sep * 1000 >= lo) & (w.sep * 1000 < hi)]; st, mv = q[q.still], q[~q.still]; lk = q.leak[~q.noinfo].mean() if len(q) else 0; star = len(mv) * lk / (1 - lk) if len(q) else 0.
        j = inj[inj.D.between(lo, hi) & (inj.f > .2)]; e = j.ok.mean() if len(j) else np.nan
        comp, ce = (eff0, .08) if hi == 200 else (((e + 1) / 2, (1 - e) / 3.46) if hi <= 500 else (.93, .05)); n = nc + len(st); a, b = poi(n); wd = np.log10(hi / lo); k = 1e4 / (N * comp * wd); T.append(dict(lo=lo, hi=hi, census=nc, listed=len(st), moving=len(mv), stars=round(star, 2), eff_census=round(e, 2), comp=round(comp, 2), comp_err=round(ce, 2), n=n, rate=round((n - star) * k, 2), rlo=round((a - star) * k, 2), rhi=round((b - star) * k, 2)))
    T = pd.DataFrame(T); T["N"] = N; T.to_csv(O + "curve.csv", index=False); print(T.drop(columns="N").to_string(index=False)); print("rate = doubles per 10,000 quasars per factor 10 in separation; efficiency 60 to 200 mas", round(eff0, 3))
    I = lambda a, b, g: np.log10(b / a) if abs(g) < 1e-9 else ((b / 1000) ** g - (a / 1000) ** g) / (g * np.log(10)); A = np.geomspace(3e-5, 2e-2, 600)
    def post(U, gs): return np.array([[sum(poisson.logpmf(r.n, a * N * r.comp * I(r.lo, r.hi, g) + r.stars) for r in U.itertuples()) for a in A] for g in gs])
    tight = T.iloc[0]; t = np.linspace(-3, 3, 31); tw = np.exp(-t * t / 2); tw /= tw.sum(); print("\nprediction for 60 to 200 mas (all doubles), seen", tight.n)
    for nm, U in (("normalised on 0.5 to 1.5 arcsec", T[(T.lo >= 500) & (T.hi <= 1500)]), ("on 0.2 to 1.5 arcsec", T[(T.lo >= 200) & (T.hi <= 1500)])):
        for law, gs in (("flat per log", [0.]), ("constant per linear separation", [1.]), ("free slope", np.linspace(-1, 3, 81))):
            l = post(U, gs); W = np.exp(l - l.max()); W /= W.sum(); X = np.array([A * N * tight.comp * I(60, 200, g) for g in gs]); o = np.argsort(X.ravel()); q = np.interp([.16, .5, .84], np.cumsum(W.ravel()[o]), X.ravel()[o]); P = [sum(k * (W * poisson.cdf(n, X * np.exp(.2 * v))).sum() for v, k in zip(t, tw)) for n in (4, 3)]; g = np.array(gs); m = (W.sum(1) * g).sum(); s = np.sqrt(max((W.sum(1) * g * g).sum() - m * m, 0))
            print(f"  {nm:34s} {law:32s} {q[1]:5.1f} ({q[0]:.1f} to {q[2]:.1f})  P(<=4) {P[0]:.2g}  P(<=3) {P[1]:.2g}" + (f"  slope {m:.2f} +- {s:.2f}" if len(gs) > 1 else f"  log L {l.max():.1f}"))
    gs = np.linspace(-1, 3, 161); l = post(T[T.hi <= 1500], gs); W = np.exp(l - l.max()).sum(1); W /= W.sum(); cw = np.cumsum(W); print("one power law over 0.06 to 1.5 arcsec: slope per log separation", np.interp([.025, .16, .5, .84, .975], cw, gs).round(2), "best log L", l.max().round(1), "flat", post(T[T.hi <= 1500], [0.]).max().round(1), "linear", post(T[T.hi <= 1500], [1.]).max().round(1))
if __name__ == "__main__": main()
