"""Second mock suite: hidden companions are drawn from the epoch injections, vetoed with their own simulated epochs, and fitted with the standard-law templates.
Per star: a companion with probability focc (whole period law), kept only if it is inside the search domain and survives the veto level.
Truth options: gravity N (Newton) or M (MOND-like, external field); law std/short/wide/twin/lowq; ecc flat (thermal) or rise (slope grows with s); flybys 0/1; mass error factor.
CLI: wb_mock2.py SUITE SEEDS(a-b) LEVEL"""
import os, sys, time, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import wbmodel as W, wbfit as F, wbtrip as Tr, wb_mock as M1
from wbtrip import D
SUITE = dict(N_std=("N", "std", .4, "flat", 0), N_none=("N", "std", 0., "flat", 0), N_short=("N", "short", .5, "rise", 0), N_wide=("N", "wide", .4, "flat", 0), N_twin=("N", "twin", .4, "mix", 0), N_lowq=("N", "lowq", .5, "flat", 0), N_fly=("N", "std", .4, "mix", 1),
             M_std=("M", "std", .4, "flat", 0), M_wide=("M", "wide", .4, "flat", 0), M_short=("M", "short", .5, "rise", 0), M_fly=("M", "std", .4, "mix", 1))
DB = float(os.environ.get('DBETA', 0))                       # offset of the true slope from the template slope, for robustness mocks
BS = (1.390, 1.280, 1.076, 1.004, 1.000)
FC = (.016, .001, .0005, .0005, .0005)
def quality(c): return c[c.ms1 & c.ms2 & c.iso & c.iso_faint & ~c.rp3 & (c.sig < .2) & (c.ruwe1 < 1.4) & (c.ruwe2 < 1.4) & (c.phot_g_mean_mag1 < 16) & (c.phot_g_mean_mag2 < 16)].reset_index(drop=True)
def make(c, inj, spec, lev, rng, idx=False):
    grav, law, focc, ecc, fly = spec; n = len(c); b = np.clip(np.digitize(c.lg.values, F.GB) - 1, 0, 4); al = np.clip(.6 + .7 * (np.log10(c.s.values) - 2.5), 0, 1.6) if ecc == "rise" else np.full(n, 1.0)
    be = np.clip(np.interp(np.log10(c.s.values), [2.3, 3.15, 3.5, 3.8, 4.15], F.BETA[::-1]) + DB, 0, None); v = W.orb(rng, n, 2.2 if ecc == 'mix' else al, be); v = np.where(rng.random(n)[:, None] < .18, W.orb(rng, n, 0., be, .7), v) if ecc == 'mix' else v; v = v * np.sqrt(M1.boost(c.lg.values, grav == "M"))[:, None]; drop = np.zeros(n, bool); dv = np.zeros((n, 2)); M = (c.M1 + c.M2).values; mt = M.copy(); vc = 29.7846918 * np.sqrt(M / c.s.values)
    for _ in range(2):
        for k in range(5):
            i = np.where((b == k) & (rng.random(n) < focc))[0]
            if not len(i): continue
            q = inj[k]; j = rng.choice(len(q["w"][law]), len(i), p=q["w"][law]); inside = rng.random(len(i)) < q["frac"][j]; i, j = i[inside], j[inside]; drop[i] |= ~(q["ok"][lev][j] & (q["ruwe"][j] < 1.4)); dv[i] += q["dv"][j]; mt[i] += q["dm"][j]
    v = v * np.sqrt(mt / M)[:, None] + dv / vc[:, None]
    if fly: z = rng.random(n) < np.where(c.lg < -10, .03, .004); r = 5 * np.sqrt(rng.random(n)); a = rng.uniform(0, 2 * np.pi, n); v = np.where(z[:, None], np.c_[r * np.cos(a), r * np.sin(a)], v)
    z = rng.random(n) < np.array(FC)[b]; r = 5 * np.sqrt(rng.random(n)); a = rng.uniform(0, 2 * np.pi, n); v = np.where(z[:, None], np.c_[r * np.cos(a), r * np.sin(a)], v)
    v = v + rng.standard_normal((n, 2)) * c.sig.values[:, None]; x = np.hypot(*v.T); k = (x < 5) & ~drop; return x[k], np.degrees(np.arctan2(np.abs(v[:, 1]), np.abs(v[:, 0])))[k], c.sig.values[k], c.lg.values[k], *((np.where(k)[0],) if idx else ())
def synth(c, inj, spec, rng):
    """Synthetic velocities for a real sample, for a dry run of the frozen script; companions are not vetoed (C1 population)."""
    c = c.reset_index(drop=True); c["i"] = np.arange(len(c)); o = c.copy(); x = np.full(len(c), np.nan); p = x.copy(); r = make(c, inj, spec, "C1", rng, idx=True); x[r[4]] = r[0]; p[r[4]] = r[1]; o["x"], o["psi"] = x, p; return o
def table():
    d = Tr.inj(); o = []
    for k in range(5):
        q = d[d.bin == k]; w = {l: Tr.weight(q, l) for l in Tr.LAW}; o.append(dict(w={l: x / x.sum() for l, x in w.items()}, frac=q.frac.values, ok={l: Tr.ok(q, l).values for l in Tr.LEV}, ruwe=q.ruwe.values, dv=np.c_[q.dva, q.dvd], dm=(q.mt - q.m).values))
    return o
def fit(x, psi, sig, lg, TB, TT, S, xmax=5.0, tie=True):
    """Free fit per bin, and a tied fit where one companion occurrence per star, f, sets the residual fraction 1-(1-f S)^2 in every bin."""
    R = []; LL = []; ff = np.linspace(0, 1, 26)
    for i in range(5):
        m = (lg >= F.GB[i]) & (lg < F.GB[i + 1]); r, L = F.fit_bin(x[m], psi[m], sig[m], TB[i], TT[i], FC[i], xmax=xmax, full=True); R.append(r); p = L.max(); e = np.exp(L - p).sum(0)     # gamma x f3
        g = np.array([[np.interp(1 - (1 - min(f * S[i], 1)) ** 2, F.F3, e[a]) for f in ff] for a in range(len(F.GAM))]); LL.append(np.log(g + 1e-300))
    if tie:
        pf = sum(np.log(np.exp(l).sum(0)) for l in LL)
        for i in range(5):
            w = np.exp(LL[i] - np.log(np.exp(LL[i]).sum(0)) + pf - pf.max()); pg = w.sum(1); pg /= pg.sum(); cd = np.cumsum(pg); q = np.interp([.16, .5, .84], cd - pg / 2, F.GAM); P = np.exp(pf - pf.max()); R[i].update(tg=q[1], tlo=q[0], thi=q[2], focc=(P * ff).sum() / P.sum())
    # one amplitude for all bins: gamma_i = K [1 + A (B_i - 1)], A = 0 Newton, A = 1 MOND-like with the Galactic external field; K is the mass scale (flat 0.85 to 1.15)
    AA = np.linspace(-2, 3, 101); KK = np.linspace(.85, 1.15, 31); P = [("A", [np.log(r["pg"] + 1e-300) for r in R])]
    if tie: P.append(("tA", [np.log(np.exp(LL[i] - np.log(np.exp(LL[i]).sum(0)) + pf - pf.max()).sum(1) + 1e-300) for i in range(5)]))
    for t, G in P:
        L = sum(np.interp(KK[:, None] * (1 + AA * (BS[i] - 1)), F.GAM, G[i]) for i in range(5)); p = np.exp(L - L.max()).sum(0); p /= p.sum(); cd = np.cumsum(p); q = np.interp([.16, .5, .84], cd - p / 2, AA)
        pk = np.exp(L - L.max()).sum(1)
        for r in R: r.update({t: q[1], t + "lo": q[0], t + "hi": q[2], t + "dl": float(np.log(np.interp(1, AA, p) + 1e-300) - np.log(np.interp(0, AA, p) + 1e-300)), t + "K": float((pk * KK).sum() / pk.sum())})
    return R
if __name__ == "__main__":
    t0 = time.time(); a, b = map(int, sys.argv[2].split("-")); lev = sys.argv[3]; c = quality(pd.read_parquet(D + "wb_cat.parquet")); I = table(); TB = F.binaries(); z = np.load(D + "wbtt_inj.npz"); li = Tr.LEV.index(lev); TT, S = z["T"][li], z["S"][li]; o = []
    st = pd.read_parquet(D + "epstats.parquet"); ok = Tr.ok(st[st.n >= 20].set_index("source_id"), lev); both = c.source_id1.map(ok).fillna(False).astype(bool) & c.source_id2.map(ok).fillna(False).astype(bool); bb = np.clip(np.digitize(c.lg, F.GB) - 1, 0, 4); pas = np.array([both[bb == b].mean() for b in range(5)])[bb]     # real pass fraction per bin; vetoed companions are dropped on top (conservative size)
    for case in sys.argv[1].split(","):
        for sd in range(a, b):
            rng = np.random.default_rng([sd, len(case), ord(case[2])]); m = c[rng.random(len(c)) < pas]; R = fit(*make(m, I, SUITE[case], lev, rng), TB, TT, S)
            o += [dict(case=case, lev=lev, seed=sd, bin=i, **{k: r[k] for k in ("gamma", "lo", "hi", "alpha", "f3", "n", "tg", "tlo", "thi", "focc", "A", "Alo", "Ahi", "Adl", "tA", "tAlo", "tAhi", "tAdl", "AK", "tAK")}, truth=float(M1.boost(m.lg[(m.lg >= F.GB[i]) & (m.lg < F.GB[i + 1])].values, case[0] == "M").mean())) for i, r in enumerate(R)]
    os.makedirs(D + "mock6", exist_ok=True); pd.DataFrame(o).to_parquet(D + f"mock6/{sys.argv[1].split(',')[0]}_{a}_{lev}_{DB}.parquet"); print(sys.argv[1:], "%.0fs" % (time.time() - t0), flush=True)
