"""Goal F: tests 1 to 3 of LOG.md (rule R3). dwdheldopen.py tag:samplefile [...]   e.g. 0_16 16_17 (main, dry run) | 17_17.5 0_16_far 16_17.5_mid (held out)"""
import os, glob, sys, subprocess, numpy as np, pandas as pd; sys.path.insert(0, "programs/dynamics"); import dwdr2 as R; from dwdfc import sma, D; from scipy.stats import beta, poisson, gamma
np.set_printoptions(linewidth=170, precision=2, suppress=True); VETO = bool(int(os.environ.get("VETO", 0))); S_ = pd.concat([pd.read_parquet(f) for f in glob.glob(D + "stat_0_16*.parquet") + glob.glob(D + "stat_17*.parquet")]); BAD = S_.source_id[S_["xs"] < 1.2 * S_["xo"]]
CAT = pd.concat([pd.read_parquet(D + f) for f in ("sample.parquet", "sample2.parquet", "sample3.parquet")]).drop_duplicates("source_id").set_index("source_id")
def stars(t, amin=.1):
    q = R.stars(t); q["bp_rp"] = q.source_id.map(CAT.bp_rp); c = q.source_id.map(CAT.parallax); q["real"] = np.where(q.acc, q.plx, q.plx5) > .8 * c; return q[q.real]
def eff(t, sel, amin=.1):
    i = pd.read_parquet(D + f"inj2_{t}.parquet"); i["acc"] = R.accept(i); return i[sel(i)]
def run(T, wide, lab=""):
    Q = pd.concat([stars(t).assign(tag=t) for t in T]); v0 = VETO & Q.acc & (Q.a < .6) & Q.source_id.isin(BAD); print("two-image veto:", int(v0.sum()), "pairs below 0.6 AU removed") if VETO else None; w = Q[Q.acc & ~Q.red & ~v0]; n = np.histogram(w.a, R.B)[0]; N = Q.tag.value_counts(); M = sum(N[t] * R.eff(t) for t in T); e1 = (.01 * R.L) @ M; g = np.random.default_rng(1); print(f"\n{lab}: {len(Q)} stars {N.to_dict()}, pairs per bin {n}, red {np.histogram(Q[Q.acc & Q.red].a, R.B)[0]}\n   expected for 1% per factor 10: {e1}"); d = {}
    for k, (a, b) in R.RG.items(): c, x = n[a:b].sum(), e1[a:b].sum(); d[k] = g.gamma(c + .5, size=200000) / x; print(f"   {k} AU: {c} pairs, {c / x:.2f}% per factor 10 ({gamma.ppf(.16, c + .5) / x:.2f} to {gamma.ppf(.84, c + .5) / x:.2f})")
    v = w[w.a.between(.6, 2.8)]; k, m = (v.e < .1).sum(), len(v); lo = beta.ppf(.05, k, m - k + 1) if k else 0; print(f"TEST 1: {k} of {m} pairs at 0.6 to 2.8 AU have e < 0.10, 95% lower limit {lo:.2f}:", "cannot decide" if m < 7 else "CONFIRMED" if lo > .5 else "NOT CONFIRMED")
    nw, sw, L2 = wide; f = g.gamma(nw + .5, size=100000) / (sw * L2); x = 0
    for t in T: i = pd.read_parquet(D + f"inj2_{t}.parquet"); i = i[(i.ei < .9) & i.ai.between(.6, 2.8)]; x = x + N[t] * np.log10(2.8 / .6) * (R.accept(i) & (i.e > .15)).mean() / (i.ei > .15).mean()      # share seen of the pairs with e > 0.15
    x *= SE; ec = (v.e > .15).sum(); p = poisson.cdf(ec, f * x).mean(); print(f"TEST 2: density of resolved pairs {100 * f.mean():.2f} +- {100 * f.std():.2f}% per factor 10 ({nw} pairs); expected untouched pairs with e > 0.15: {f.mean() * x:.1f}, found {ec}, p {p:.2g}:", "CONFIRMED" if p < .00135 else "NOT CONFIRMED")
    p1, p2 = (d["0.8 to 2.8"] >= d["0.1 to 0.6"]).mean(), (d["0.8 to 2.8"] >= 100 * g.gamma(nw + .5, size=200000) / (sw * L2)).mean(); print(f"TEST 3: 0.8 to 2.8 AU not below 0.1 to 0.6 AU: p {p1:.2g}; not below the resolved pairs: p {p2:.2g}:", "CONFIRMED" if max(p1, p2) < .05 else "NOT CONFIRMED"); return Q, w
SE = 62 / 63 * .92       # share of ordinary binaries at these separations with e > 0.15 (set from the control sample below)
if __name__ == "__main__":
    T = sys.argv[1:]; held = "17_17.5" in T or "0_16_far" in T; c = pd.read_parquet(D + "ctl_ecc.parquet"); SE = (c.e > .15).mean(); print("share of ordinary binaries with e > 0.15: %.2f of %d, e < 0.10: %.2f" % (SE, len(c), (c.e < .1).mean()))
    o = subprocess.run([sys.executable, "programs/dynamics/dwdwide.py", "all" if held and "0_16" in T else "held" if held else "main"], capture_output=True, text=True).stdout; l = [x for x in o.split("\n") if x.startswith("240 to 1500")][0] if held else [x for x in o.split("\n") if x.startswith("120 to 1500")][0]; W = (int(l.split("pairs ")[1].split()[0]), int(l.split("enough ")[1].split(",")[0]), np.log10(1500 / (240 if held else 120))); print(l); Q, w = run(T, W, "ALL TOGETHER"); Q[Q.acc].to_parquet(D + "r3_" + "_".join(T) + ".parquet")
    if len(T) > 1: [run([t], W, "alone " + t) for t in T]
    print(w[w.a.between(.6, 7)][["source_id", "g", "plx", "P", "a", "e", "A", "z", "x2", "tag"]].sort_values("a").round(3).to_string(index=False))
