"""B1 verdict: which exposure X = n t (at dispersion sigma) reproduces the field over cluster ratios by period? Poisson likelihood with the retrograde field sample (astrometry 0.4-2.2, 2.2-4.5, 4.5-13 yr; velocities 20-146 d, loose host rule).
Models: one X for all stars; lognormal spread of X (sigma_lnX free); fraction q of stars never exposed + rest at X; flat (never born). Exchanged massive companions: 'wd' keeps them as white dwarfs (0.109 m + 0.394, adiabatic widening) when a > 5 au, else removed."""
import sys, glob, re, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); from b1read import f0, B
b0 = pd.read_csv("data/clusters/b0_bins.csv"); v = b0[(b0.set == "retro") & (b0.kind == "velocity") & (b0.fill == .9) & (b0.TC == 28) & (b0.hi <= 146)]; import compare as C
c, _ = C.load(); F = pd.read_parquet("data/clusters/fieldall.parquet"); F = F[F.vphi < 0]; T = [(v.kf.sum(), v.bf.sum(), v.ef.sum(), v.kc.sum(), v.bc.sum(), v.ec.sum())]
for P in ((.3, 2.2), (2.2, 4.5), (4.5, 13)): x, y = C.rate(F, P=P), C.rate(c, P=P); T.append((x[0], x[3], x[2], y[0], y[3], y[2]))
T = np.array(T, float); fr = (T[:, 0] - T[:, 1]) / T[:, 2]; ex = fr * T[:, 5]; print("expected at field rate", ex.round(1), "found", T[:, 3], "ratio", (ex / (T[:, 3] - T[:, 4])).round(2)); rng = np.random.default_rng(0)
FR = rng.gamma(T[:, 0][:, None] + .5, 1, (4, 400)) / T[:, 2][:, None]
def lnL(S):
    """S = surviving fraction in the 4 bins; marginal over the field counts"""
    m = T[:, 4][:, None] + FR * T[:, 5][:, None] * np.maximum(S, 1e-4)[:, None]; l = (T[:, 3][:, None] * np.log(m) - m).sum(0); return np.log(np.mean(np.exp(l - l.max()))) + l.max()
Sg = np.linspace(.02, 1, 200); L0 = max(lnL(np.full(4, s)) for s in Sg); print("flat model: best ratio %.1f" % (1 / Sg[np.argmax([lnL(np.full(4, s)) for s in Sg])]))
X = np.logspace(12, 15, 46)
def surv(fs, wd):
    N = np.zeros((len(X), 5)); D = np.zeros(5)
    for fn in fs:
        d = pd.read_parquet(fn); m = d.m2.values.copy(); a = d.a.values.copy(); big = m > .8; mw = .109 * m + .394; keep = big & (a > 5) & wd; a = np.where(keep, a * (.8 + m) / (.8 + mw), np.where(big, np.nan, a)); m = np.where(big, mw, m); d["P"] = np.sqrt(a ** 3 / (.8 + m)); i0 = d[d.X == 0].drop_duplicates("i").set_index("i"); w = f0(i0.P0.values)
        for j, (lo, hi) in enumerate(B): D[j] += w[((i0.P0 >= lo) & (i0.P0 < hi)).values].sum()
        for k, x in enumerate(X):
            s = d[d.X <= x].drop_duplicates("i", keep="last").set_index("i").loc[i0.index]
            for j, (lo, hi) in enumerate(B): N[k, j] += w[((s.P >= lo) & (s.P < hi)).values].sum()
    return (N / D)[:, :4], D
sig = {}
for fn in glob.glob("data/clusters/b1/s*.parquet"): g = re.search(r"/s([\d.]+)_(\w+)_(\d+)", fn); sig.setdefault((float(g[1]), g[2]), []).append(fn)
for (s, mf), fs in sorted(sig.items()):
    for wd in (0,):
        S, D = surv(fs, wd); one = [lnL(q) for q in S]; k = int(np.argmax(one)); lx = np.log(X); bl = (-1e9,); bq = (-1e9,)
        for mu in lx:
            for sd in (.5, 1, 1.5, 2, 3, 4, 6):
                g = np.exp(-.5 * ((lx - mu) / sd) ** 2); lo = .5 * 0; from math import erf; cdf = lambda z: .5 * (1 + erf(z / 2 ** .5)); pl, ph = cdf((lx[0] - mu) / sd), 1 - cdf((lx[-1] - mu) / sd); m = pl * S[0] + ph * S[-1] + (1 - pl - ph) * (g[:, None] * S).sum(0) / g.sum(); l = lnL(m); bl = max(bl, (l, np.exp(mu), sd, tuple((1 / m).round(1))))
        for j in range(len(X)):
            for q in np.arange(0, .4, .02): m = q + (1 - q) * S[j]; l = lnL(m); bq = max(bq, (l, X[j], q, tuple((1 / m).round(1))))
        print(f"sigma {s:g} {mf} wd {wd} (binaries {D[1:4].sum():.0f}): one X {X[k]:.1e} 2dlnL {2*(one[k]-L0):.1f} R {(1/S[k]).round(1)} | lognormal X {bl[1]:.1e} width {bl[2]} 2dlnL {2*(bl[0]-L0):.1f} R {bl[3]} | unexposed fraction {bq[2]:.2f}, X {bq[1]:.1e} 2dlnL {2*(bq[0]-L0):.1f} R {bq[3]}")
print("two-phase model: 2dlnL against flat, best unexposed fraction, by exposure of the rest")
for (s, mf), fs in sorted(sig.items()):
    S, D = surv(fs, 0); o = []
    for x in (5e13, 1e14, 2e14, 3e14, 4e14, 5e14, 7e14, 1e15): j = np.argmin(np.abs(np.log(X / x))); b = max((lnL(q + (1 - q) * S[j]), q) for q in np.arange(0, .3, .01)); o.append(f"{x:.0e}: {2*(b[0]-L0):.1f} (q {b[1]:.2f})")
    print(f"  sigma {s:g} {mf}: " + ", ".join(o))
    j = np.argmin(np.abs(np.log(X / 2.4e12))); print("     surviving fraction at the exposure of today's clusters over 12 Gyr (n = 200 pc^-3): %s; at n = 700 (complete mixing) %s" % (S[j].round(2), S[np.argmin(np.abs(np.log(X / 8.4e12)))].round(2)))
