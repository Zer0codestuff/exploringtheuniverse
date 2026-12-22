"""Wide binaries of globular cluster giants: one code path for real data, visit sign-flip null and injected orbits.
Statistic, always with scan-angle harmonics (2, 3) as nuisance and transits with a neighbour in the window removed:
 T7 = acceleration against constant motion, To = best sinusoid with period 0.4 to 12 yr against constant motion.
STARS=table EP=dirs wide.py out nproc nflip ninj   -> rows with kind = data, flip, inj (iP, iM2, ie, ici)"""
import sys, os, glob, time, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import fitlib as F, bhscan as B, nbmask as N, inject as I
from concurrent.futures import ProcessPoolExecutor
FR = np.arange(1 / 12, 2.5, 1 / 36); H = (2, 3)
def quad(X, t, th): q = np.zeros((len(X), 2)); n = len(t); q[:n, 0] = .5 * t ** 2 * np.sin(th); q[:n, 1] = .5 * t ** 2 * np.cos(th); return np.ascontiguousarray(np.hstack([X, q]))
def test(g, D):
    t, th, fw, y, se = B.prep(g); w = 1 / se ** 2; plx = 1 / D + B.ZP; X0 = F.xbase(t, th, fw, y, w, plx, B.EPLX, H)[0][:len(t)]; k = np.ones(len(t), bool); o = {}
    for it in range(8):                                   # clip around the better of the two models, start from the smooth one
        X, yy, ww = F.xbase(t[k], th[k], fw[k], y[k], w[k], plx, B.EPLX, H); X7 = quad(X, t[k], th[k]); c0, p0 = F._chol_solve_chi2(X, yy, ww); c7, p7 = F._chol_solve_chi2(X7, yy, ww)
        c0_, C, a = F.pgramX(X, yy, ww, t[k], th[k], FR); i = int(np.argmin(C))
        if it and C[i] < c7:
            f = FR[i]; S = lambda t, th: np.c_[np.cos(th) * np.cos(2 * np.pi * f * t), np.sin(th) * np.cos(2 * np.pi * f * t), np.cos(th) * np.sin(2 * np.pi * f * t), np.sin(th) * np.sin(2 * np.pi * f * t)]
            Xo = np.ascontiguousarray(np.hstack([X, np.vstack([S(t[k], th[k]), np.zeros((len(X) - k.sum(), 4))])])); po = F._chol_solve_chi2(Xo, yy, ww)[1]; r = y - np.hstack([X0, S(t, th)]) @ po
        else: r = y - quad(X0, t, th) @ p7
        r = r / se; sc = max(1.4826 * np.median(np.abs(r)), 1); k2 = np.abs(r) < 4.5 * sc
        if it and (k2 == k).all(): break
        k = k2
    n = int(k.sum()); C5 = np.array([F.lin(t[k], th[k], fw[k], y[k], w[k], 1, plx, B.EPLX)[0], F.lin(t[k], th[k], fw[k], y[k], w[k], 1, 0, -1)[0]])
    cv = np.linalg.pinv((X7 * ww[:, None]).T @ X7); s = max(1, c7 / max(n - 11, 1))
    return dict(n=n, nout=len(t) - n, sc=sc, T7=(n - 11) * np.log(c0 / c7), To=(n - 13) * np.log(c0 / C[i]), P=1 / FR[i], a=a[i], A=a[i] * D * FR[i] ** (2 / 3), acc=np.hypot(p7[-2], p7[-1]) * D, eacc=np.sqrt((cv[-1, -1] + cv[-2, -2]) / 2 * s) * D,
                s2=min(C[i], c7) / max(n - 12, 1), Splx=(n - 5) * np.log(C5[0] / C5[1]))
def job(a):
    s, D, g, nf, ni = a; R = []; g = g.sort_values("t")
    try: R.append(dict(kind="data", **test(g, D)))
    except Exception as e: return pd.DataFrame([dict(kind="err", source_id=s)])
    for f in range(1, nf + 1): R.append(dict(kind="flip", **test(B.flip(g, D, (int(s) * 7 + f) % (1 << 60)), D)))
    r = np.random.default_rng(int(s) % (1 << 61))
    if ni and R[0]["T7"] < 20 and R[0]["To"] < 30:
        for _ in range(ni):
            P = np.exp(r.uniform(np.log(.4), np.log(400))); e = r.uniform(0, .95); ci = r.uniform(-1, 1); M2 = r.uniform(.1, .8); h = g.copy()
            h["w"] = h.w + I.orbit(h.t.values, h.th.values, D, .8, M2, P, e, r.uniform(), ci, r.uniform(0, 6.2832), r.uniform(0, 6.2832)); R.append(dict(kind="inj", iP=P, iM2=M2, ie=e, ici=ci, **test(h, D)))
    d = pd.DataFrame(R); d["source_id"] = s; return d
if __name__ == "__main__":
    out, npr, nf, ni = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); lim = int(sys.argv[5]) if len(sys.argv) > 5 else 10 ** 9
    s = pd.read_parquet(os.environ.get("STARS", "data/clusters/stars.parquet")).set_index("source_id"); s = s[s.mem & (s.phot_g_mean_mag < 16.05) & (s.ipd_frac_multi_peak <= 5) & ~(s.ipd_gof_harmonic_amplitude > .3)]; print("sample", len(s), flush=True)
    fs = sorted(f for x in os.environ.get("EP", "g1,g2").split(",") for f in glob.glob(f"data/clusters/ep/{x}/*.parquet"))[:lim]; t0 = time.time(); L = []
    with ProcessPoolExecutor(npr) as ex:
        for b in range(0, len(fs), 40):
            o = f"{out}.part{b//40}"
            if not os.path.exists(o):
                e = pd.concat([pd.read_parquet(f) for f in fs[b:b + 40]]); e = e[e.source_id.isin(s.index)]; J = []
                for i, g in e.groupby("source_id"):
                    nb = N.neigh(s.cluster[i], i) if s.cluster[i] != "FIELD" else None; g = g[~N.hit(nb, g.th.values)]
                    if (~g.bl).sum() >= 40: J.append((i, s.D[i], g, nf, ni))
                (pd.concat(ex.map(job, J, chunksize=8)) if J else pd.DataFrame()).to_parquet(o); print(b, len(fs), len(J), f"{time.time()-t0:.0f}s", flush=True)
            L.append(pd.read_parquet(o))
    d = pd.concat(L).drop_duplicates(["source_id", "kind", "iP", "T7"]); d.to_parquet(out)
