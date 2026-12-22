"""Expected number of stars that pass the FROZEN heavy-lens rule in the whole second pass (ja20 + jc), for the standard population of galmodel.py (seed 1): heavy_expect.py nproc n_per_type -> data/lensing/heavy_expect.parquet
Events are drawn from the model in proportion to their rate, put on real stars of the same brightness (real residuals), and sent through channels A and C, tiers 1 to 3, the final rule and pass2_mass.py. Lens light is ignored. Written before the jc passes were read."""
import os; os.environ["OMP_NUM_THREADS"] = "1"
import sys, time, numpy as np, pandas as pd, multiprocessing as mp
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); os.chdir(R); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]; sys.dont_write_bytecode = True
TY = ("BH", "NS", "WD", "MS")
def model(): f = pd.read_parquet("data/lensing/galmodel_1.parquet"); return f[(f.sn > 3) & (f.gain > 20) & (f.nev >= 2) & (f.thE < 60) & (f.thE > .3) & (f.tE < 100)]
def heavy(r): return bool(r["loss1.4b"] > 6 and r["G_quintic"] - r["G_lens"] > 10 and r["pos_neigh"] - r["pos_lens"] > 20)
def sims(a):
    import store, lc, scan, joint, ephem, chan_a, chan_c, cuts_a, cuts_v2, final_a, ofit, pass2_mass as PM; from inject import inject
    seed, n = a; g = np.random.default_rng(seed); f = model(); names = chan_a.ready(); ix = lc.index(); out = []; D = {k: x.sample(n, replace=True, weights=x.w, random_state=seed * 10 + j) for j, (k, x) in enumerate((k, f[f.k == k]) for k in TY)}; Q = [e for k in TY for e in D[k].itertuples()]; g.shuffle(Q)
    while Q:
        nm = g.choice(names); d, s = store.load(nm); st = pd.read_parquet(f"{store.OUT}/stat/{nm}.parquet"); good = (st.nt.values >= 25) & (st.c5.values / st.nt.values < 4)
        for _ in range(min(12, len(Q))):
            e = Q.pop(); c = np.where(good & (np.abs(s.g.values - e.g) < .3))[0]; c = c if len(c) else np.where(good & (np.abs(s.g.values - e.g) < 1.5))[0]
            if not len(c): Q.insert(0, e); continue
            i = g.choice(c); z = lc.get([int(s.source_id.values[i])], ix).get(int(s.source_id.values[i]))
            if z is None: Q.insert(0, e); continue
            v, bad = chan_a.star(d, i); tp, m = chan_a.clean(*z, bad)
            if len(v[0]) < 25 or len(tp) < 20: Q.insert(0, e); continue
            ra, de = s.ra0[i], s.dec0[i]; phi = g.uniform(-3.14, 3.14); y = v[2].copy(); v[2] = inject(v[0], v[1], y, v[6], v[7], e.t0, e.tE, e.u0, phi, e.piE, e.thE); pE, pN = ephem.factors(tp * ephem.YR + ephem.TREF, ra, de); dm = np.empty(len(tp)); joint.dmag(np.array([e.t0, np.log(e.tE), e.u0, phi, np.log(e.piE)]), tp, pE, pN, dm); mm = m + dm; r = scan.star(*v[:6], scan.GRID, scan.FREQ, scan.PRE, False); H = []; g9 = np.fmin(r[3], r[4]); red = max(np.fmin(g9, r[5]) / r[0], 1.)
            x = pd.DataFrame([np.r_[i, len(tp), r, chan_a.chain(v, r, tp, mm, ra, de)]], columns=chan_a.COL)
            if np.isfinite(x.p_c[0]) and (cuts_a.tier1(cuts_a.feats(x, "p"))[0] or cuts_v2.tier2(cuts_v2.feats(x, "p"))[0]): H.append(x.iloc[0])
            if (r[1] - g9) / red > 20:
                bb = chan_c.bump(*chan_c.days(tp, mm), chan_c.GRID)
                if chan_c.good(bb).any():
                    x = pd.DataFrame([np.r_[i, len(tp), r, chan_c.chain(v, r, tp, mm, ra, de, bb)]], columns=chan_a.COL)
                    if np.isfinite(x.p_c[0]) and cuts_v2.tier3(x, "p")[0]: H.append(x.iloc[0])
            q = dict(k=e.k, M=e.M, thE=e.thE, tE=e.tE, piE=e.piE, u0=e.u0, t0=e.t0, g=e.g, sn=e.sn, gain=e.gain, ratio=e.ratio, nev=e.nev, tier=len(H), final=0, heavy=0)
            for h in H:
                try:
                    sc = final_a.score(v, tp, mm, ra, de, np.array([h.p_t0, np.log(h.p_tE), h.p_u0, h.p_phi, np.log(h.p_piE)]), h.p_noise * max(1., (h.p_cp / (len(tp) - 4)) ** .5))
                    if not bool(final_a.ok(pd.Series(sc))): continue
                    q["final"] = 1; V = ofit.visits(v, 0.); rd = max(1., h.p_ca / (h.s_nt - 10)); noise = h.p_noise * max(1., h.p_cp / (len(tp) - 4)) ** .5
                    A = pd.DataFrame(dict(t=V[0], scan_angle=V[1], w=V[2], sigma=np.hypot(V[3] * rd ** .5, .02), parallax_factor=V[5], pE=V[6], pN=V[7])); B = pd.DataFrame(dict(t=tp, mag=mm, err=np.hypot(noise, .0005), pE=pE, pN=pN)); PM.GA.export = lambda _s, z=(A, B, h, ra, de): z
                    p = PM.one(0, "real"); q.update({a_: p[a_] for a_ in ("best", "loss1.4", "loss1.4b", "loss2.3b", "low4b", "G_quintic", "G_lens", "pos_neigh", "pos_lens")}); q["heavy"] = int(heavy(p)); break
                except Exception as x_: print("score", repr(x_)[:150], flush=True)
            out.append(q)
    return pd.DataFrame(out)
def summary(d):
    f = model(); T = f.groupby("k").w.sum()
    for k in TY:
        x = d[d.k == k]; n = len(x); N = T[k]; print(f"{k}: model events {N:.2f}, simulated {n}, after tiers {N * (x.tier > 0).mean():.2f}, after the final rule {N * x.final.mean():.2f}, HEAVY RULE {N * x.heavy.mean():.3f} +- {N * np.sqrt(max(x.heavy.sum(), 1)) / n:.3f}, of these below 1.4 Msun {N * (x.heavy * (x.M < 1.4)).mean():.3f}, below 2.3 {N * (x.heavy * (x.M < 2.3)).mean():.3f}")
    print("all types, heavy rule:", round(sum(T[k] * d[d.k == k].heavy.mean() for k in TY), 2))
if __name__ == "__main__":
    n, N = int(sys.argv[1]), int(sys.argv[2]); T0 = time.time(); F = "data/lensing/heavy_expect.parquet"; O = []
    with mp.get_context("spawn").Pool(n) as p:
        for x in p.imap_unordered(sims, [(500 + j, 10) for j in range(N // 10)]): O.append(x); pd.concat(O).to_parquet(F); print(len(O) * 40, f"{time.time()-T0:.0f} s", flush=True)
    summary(pd.concat(O)); print("HEAVY EXPECT DONE", flush=True)
