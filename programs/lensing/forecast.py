"""Do the positions forecast the light curve? forecast.py real|mirror nproc -> data/lensing/forecast_<kind>.parquet for every channel A star that passes final_a (or, with 'all', every tier 1 star).
Astrometry-only lens posterior (blindpred.py), then: amplitude of the forecast of the best astrometric fit in the light curve, light-curve gain of the posterior draws, chance fraction among comparison light curves of similar brightness, best orbit of any period, worst one-visit drop.
For mirror stars the light curve is reflected: any success is a false alarm."""
import sys, os, numpy as np, pandas as pd, multiprocessing as mp
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
import look, ofit, ephem, store, lc, odd
from refine import lens_vec
def job(a):
    import dynesty, glob
    sid, kind = a
    try:
        r, v, tp, m, ra, de = look.get(int(sid)); m = m if kind == "real" else 2 * np.median(m) - m; V = ofit.visits(v, 0.); t, th, y, s, _, fw, pE, pN = V; S, C = np.sin(th), np.cos(th); n = len(t); e = np.hypot(s, .02); X5 = np.array([S, C, fw, t * S, t * C]); W = 1 / e; Q = np.linalg.qr((X5 * W).T)[0]; yp = y * W; yp = yp - Q @ (Q.T @ yp); c0 = yp @ yp; gE, gN = ephem.factors(tp * ephem.YR + ephem.TREF, ra, de)
        pt = lambda u: np.array([-2.94 + 5.5 * u[0], np.log(5 / 365.25) + u[1] * np.log(3 * 365.25 / 5), 12 * (u[2] - .5), 2 * u[3] - 1, 2 * u[4] - 1]); vec = lambda x: np.array([x[0], x[1], x[2], np.arctan2(x[3], x[4]), np.log(max(np.hypot(x[3], x[4]), 1e-4))])
        def ll(x): z = np.empty(n); d = np.empty(n); lens_vec(vec(x), t, S, C, pE, pN, n, z, d); z = z * W; z = z - Q @ (Q.T @ z); q = z @ z + 1e-9; h = max(z @ yp / q, 0.); return -.5 * (c0 - 2 * h * (z @ yp) + h * h * q) - .5 * np.log(q), np.array([h, c0 - 2 * h * (z @ yp) + h * h * q])
        N = dynesty.NestedSampler(ll, pt, 5, nlive=500, sample="rwalk", walks=35, blob=True, rstate=np.random.default_rng(3)); N.run_nested(dlogz=.3, print_progress=False); z = N.results; w = np.exp(z.logwt - z.logz[-1]); g = np.random.default_rng(1); i = g.choice(len(w), 400, p=w / w.sum()); P = z.samples[i]; b = z.blob[:, 1].argmin(); x = z.samples[b]
        def dm(x): A = np.empty(len(tp)); ofit.amp(vec(x), tp, gE, gN, A); return 2500 * np.log10(A)
        Y = 1e3 * (np.median(m) - m); sg = max(1.4826 * np.median(np.abs(Y)), 1.5); D = dm(x); D0 = D - D.mean(); amp = (D0 @ (Y - Y.mean())) / (D0 @ D0); ea = sg / np.sqrt(D0 @ D0)
        def gain(tt, yy):
            sq = max(1.4826 * np.median(np.abs(yy)), 1.5); u2 = ((tt[None] - P[:, :1]) / np.exp(P[:, 1:2])) ** 2 + P[:, 2:3] ** 2; M = 2500 * np.log10((u2 + 2) / np.sqrt(u2 * (u2 + 4))); f = lambda q: np.minimum(((q - np.median(q, -1, keepdims=True)) / sq) ** 2, 25).sum(-1); h = f(yy[None]) - f(yy[None] - M); return h.max(), h.mean()
        G = gain(tp, Y); cmp = []; F = [r.file] + [q for q in store.names() if q[:3] == r.file[:3]][:12]
        for nm in dict.fromkeys(F):
            q = pd.read_parquet(f"{store.OUT}/src/{nm}.parquet", columns=["source_id", "g"]); I = q.source_id.values[(np.abs(q.g - r.g) < .7).values][:1000]; L = lc.get(I[I != sid])
            for k in L:
                a_, b_ = L[k]; o = np.isfinite(b_)
                if o.sum() >= 40: b_ = 1e3 * (np.median(b_[o]) - b_[o]); cmp.append(gain(a_[o], b_))
        cmp = np.array(cmp); k = odd.first(X5, t, S, C, fw, y, e); zz = np.empty(n); d_ = np.empty(n); lens_vec(vec(x), t, S, C, pE, pN, n, zz, d_); Ll = odd.like(np.vstack([X5, zz]), y, e)
        dr = []
        for j in range(n): o = np.arange(n) != j; dr.append(odd.like(X5[:, o], y[o], e[o]) - odd.like(np.vstack([X5, zz])[:, o], y[o], e[o]))
        q = lambda c: np.quantile(c, [.16, .5, .84]); return dict(source_id=int(sid), g=r.g, nv=n, c0=c0, c1=z.blob[b, 1], t0=x[0], tE=np.exp(x[1]) * 365.25, u0=abs(x[2]), thE=z.blob[b, 0], t0_lo=q(P[:, 0])[0], t0_hi=q(P[:, 0])[2], amp=amp, eamp=ea, peak=D.max(), noise=sg, gain=G[0], gmean=G[1], ncmp=len(cmp), p_best=(cmp[:, 0] >= G[0]).mean(), p_mean=(cmp[:, 1] >= G[1]).mean(), L_none=odd.like(X5, y, e), L_lens=Ll, L_orbit=k[0], P_orbit=k[4][0], e_orbit=k[4][1], drop_min=min(dr))
    except Exception as ex: print(sid, repr(ex)[:200], flush=True); return None
if __name__ == "__main__":
    kind = sys.argv[1]; d = pd.read_parquet(f"{R}/data/lensing/final_a_{kind}.parquet"); d = d if "all" in sys.argv else d[d.ok]
    with mp.get_context("spawn").Pool(int(sys.argv[2])) as p: o = pd.DataFrame([x for x in p.imap_unordered(job, [(i, kind) for i in d.source_id]) if x])
    o.to_parquet(f"{R}/data/lensing/forecast_{kind}.parquet"); pd.set_option("display.width", 300); pd.set_option("display.max_columns", 60); print(o.round(3).to_string())
