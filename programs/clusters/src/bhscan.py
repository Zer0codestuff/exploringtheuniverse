"""Orbit scan of cluster stars from binned golden-sample epochs, with the cluster distance as parallax prior.
Per star: robust 5p fit, 9-parameter sinusoid scan (P 0.05 to 30 yr), Kepler refinement for the significant ones, A = a_phot[AU]/P^(2/3)."""
import sys, os, glob, time, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import fitlib as F, gctab as gt
FR = np.r_[np.arange(1/30, 1, 1/45), np.arange(1, 20, 1/30)]           # cycles per year
EPLX = 0.03; ZP = -0.035

def prep(g):
    """All transits -> arrays (t, th, fw, y, se). Flagged ones keep their measured scatter: multi-peak 1.4, attitude flag 1.15, blended 4 times the
    clean error (318,508 clean and 45,703 flagged transits of cluster members, residuals against the clean fit)."""
    k = np.where(g.bl.values, 4.0, np.where(g.mp.values, 1.4, np.where(g.bad.values, 1.15, 1.0)))
    return g.t.values, g.th.values, g.fw.values, g.w.values, k * g.s.values * np.sqrt(np.maximum(g.chi.values, 1))

def robust(t, th, fw, y, se, model, nit=8, cl=4.5):
    """Iterate fit(k) -> residuals and clip at cl times the MAD scale. model(k) returns residuals for all points."""
    k = np.ones(len(t), bool)
    for _ in range(nit):
        r = model(k) / se; sc = max(1.4826 * np.median(np.abs(r)), 1); k2 = np.abs(r) < cl * sc
        if (k2 == k).all(): break
        k = k2
    return k, sc

def star(t, th, fw, y, se, D, floor=0.0, full=True):
    se = np.hypot(se, floor); plx = 1 / D + ZP; B = F.base(t, th, fw, 1); w = 1 / se ** 2
    m0 = lambda k: y - B @ F.lin(t[k], th[k], fw[k], y[k], w[k], 1, plx, EPLX)[1]
    k0, sc0 = robust(t, th, fw, y, se, m0)
    # candidate frequencies from the robust subset; then re-clip around the best sinusoid so real signals are not clipped away
    k = k0
    for _ in range(3):
        c0, C, a = F.pgram(t[k], th[k], fw[k], y[k], w[k], FR, plx, EPLX); i = int(np.argmin(C)); P = 1 / FR[i]
        q = F.kchi(t[k], th[k], fw[k], y[k], w[k], P, 0.0, 0.0, plx, EPLX)[1]; u = 2 * np.pi * t / P
        r = (y - B @ q[:5] - np.cos(th) * (q[5] * np.cos(u) + q[7] * np.sin(u)) - np.sin(th) * (q[6] * np.cos(u) + q[8] * np.sin(u))) / se
        sc = max(1.4826 * np.median(np.abs(r)), 1); k2 = np.abs(r) < 4.5 * sc
        if (k2 == k).all(): break
        k = k2
    n = k.sum(); c0, C, a = F.pgram(t[k], th[k], fw[k], y[k], w[k], FR, plx, EPLX); i = int(np.argmin(C))
    o = dict(n=len(t), nk=int(n), sc0=sc0, sc=sc, c0=c0, c1=C[i], P=1 / FR[i], a=a[i], S=(n - 11) * np.log(c0 / C[i]), semed=np.median(se))
    c2, p2, _ = F.lin(t[k], th[k], fw[k], y[k], w[k], 2, plx, EPLX); o.update(acc=np.hypot(p2[5], p2[6]), S7=(n - 7) * np.log(c0 / c2))
    if full and o["S"] > 30:
        top = []; 
        for j in np.argsort(C):
            if all(abs(FR[j] - x) > .12 for x in top): top.append(FR[j])
            if len(top) == 4: break
        z = F.kfit(t[k], th[k], fw[k], y[k], w[k], plx, EPLX, [1 / x for x in top]); o.update(kP=z["P"], ke=z["e"], kph=z["ph"], ka=z["a"], kc=z["chi2"], kplx=z["p"][2], SK=(n - 12) * np.log(c0 / z["chi2"]))
    return o

def load(dirs):
    return pd.concat([pd.read_parquet(f) for d in dirs for f in glob.glob(f"{d}/*.parquet")]).drop_duplicates(["source_id", "tid"])

FLIP = int(os.environ.get("FLIP", 0))
def flip(g, D, seed):
    """Null data: residuals of the robust 5p fit with one random sign per visit (transits closer than 1 day), everything else kept."""
    g = g.sort_values("t").copy(); t, th, fw, y, se = prep(g); B = F.base(t, th, fw, 1); w = 1 / se ** 2; plx = 1 / D + ZP
    k, _ = robust(t, th, fw, y, se, lambda k: y - B @ F.lin(t[k], th[k], fw[k], y[k], w[k], 1, plx, EPLX)[1]); m = B @ F.lin(t[k], th[k], fw[k], y[k], w[k], 1, plx, EPLX)[1]
    v = np.r_[0, np.cumsum(np.diff(t) > 1 / 365.25)]; g["w"] = m + (y - m) * np.random.default_rng(seed).choice([-1, 1], v[-1] + 1)[v]; return g

def _job(a):
    s, D, g = a
    try:
        if FLIP: g = flip(g, D, (int(s) + FLIP) % (1 << 60))
    except Exception as e: return dict(source_id=s, D=D, err="flip " + str(e)[:80])
    try: return dict(source_id=s, D=D, **star(*prep(g), D))
    except Exception as e: return dict(source_id=s, D=D, err=str(e)[:80])

if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    d, out, npr = sys.argv[1], sys.argv[2], int(sys.argv[3]); L = pd.read_parquet(sys.argv[4]).set_index("source_id")
    done = set(); R = []; t0 = time.time(); fs = sorted(glob.glob(d + "/*.parquet"))
    with ProcessPoolExecutor(npr) as ex:
        for b in range(0, len(fs), 40):
            o = f"{out}.part{b//40}"
            if os.path.exists(o): R.append(pd.read_parquet(o)); continue
            e = pd.concat([pd.read_parquet(f) for f in fs[b:b+40]]); e = e[e.source_id.isin(L.index)]
            J = [(s, L.D[s], g) for s, g in e.groupby("source_id") if (~g.bl).sum() >= 20]
            r = pd.DataFrame(ex.map(_job, J, chunksize=20)); r.to_parquet(o); R.append(r); print(b, len(fs), len(r), f"{time.time()-t0:.0f}s", flush=True)
    pd.concat(R).to_parquet(out)
