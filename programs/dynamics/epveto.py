"""Epoch-level companion search for wide-binary members, with injections through the identical code.
Statistics per star (scale-free, noise = CCD error + magnitude floor in quadrature, N transits, RSS = weighted residual sum):
  T7   = N ln(RSS5/RSS7)            acceleration
  TO   = max_f N ln(RSS5/RSS9(f))   circular photocentre orbit, 200 frequencies 1/11 .. 20 per yr
  R    = sqrt(RSS5/(N-5))           scatter relative to the noise floor for its magnitude
CLI: epveto.py stats NPROC   -> data/dynamics/epstats.parquet"""
import os, sys, glob, time, numpy as np, pandas as pd
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cdnraw as C
FR = np.linspace(1 / 11, 20, 200); D = C.ROOT + "/data/dynamics/"; FLOOR = D + "epfloor.npz"


def floor(G):
    if not os.path.exists(FLOOR): return np.full(np.shape(G), .03)
    z = np.load(FLOOR); return np.interp(G, z["G"], z["j"])


class Star:
    def __init__(self, sid, G):
        b = C.load(sid); self.n = len(b)
        if self.n < 20: return
        self.t, self.s, self.c, self.fw, self.w = b.t.values, np.sin(b.th.values), np.cos(b.th.values), b.fw.values, b.w.values; self.e = np.hypot(b.s.values, floor(G))
        t, s, c = self.t, self.s, self.c; W = 1 / self.e; self.W = W; X = np.c_[s, c, self.fw, t * s, t * c] * W[:, None]; self.Q, _ = np.linalg.qr(X); self.pin = np.linalg.pinv(X)
        a = np.c_[t * t * s, t * t * c] * W[:, None]; a -= self.Q @ (self.Q.T @ a); self.A, _ = np.linalg.qr(a); self.Xa = np.linalg.pinv(np.c_[X, .5 * t * t * s * W, .5 * t * t * c * W])
        ph = 2 * np.pi * FR[:, None] * t; o = np.stack([s * np.cos(ph), c * np.cos(ph), s * np.sin(ph), c * np.sin(ph)], -1) * W[:, None]; o -= self.Q @ np.einsum("nk,fnj->fkj", self.Q, o); self.B = np.linalg.qr(o)[0]

    def stats(self, w):
        """w: (nsim, N) along-scan data [mas]. Returns T7, TO, R, fbest, pm (nsim,2), acc (nsim,2)."""
        y = np.atleast_2d(w) * self.W; r = y - (y @ self.Q) @ self.Q.T; S = (r * r).sum(1) + 1e-30; n = self.n; d7 = ((r @ self.A) ** 2).sum(1); B = np.moveaxis(self.B, 2, 1).reshape(-1, n); do = ((r @ B.T) ** 2).reshape(len(y), len(FR), 4).sum(-1); j = do.argmax(1); do = do[np.arange(len(y)), j]
        return -n * np.log1p(-np.minimum(d7 / S, .999999)), -n * np.log1p(-np.minimum(do / S, .999999)), np.sqrt(S / (n - 5)), FR[j], (y @ self.pin.T)[:, 3:5], (y @ self.Xa.T)[:, 5:7]


def one(a):
    sid, G = a
    try:
        z = Star(sid, G)
        if z.n < 20: return dict(source_id=sid, n=z.n)
        T7, TO, R, f, pm, ac = z.stats(z.w); ea = np.sqrt((z.Xa ** 2).sum(1))[5:7]
        return dict(source_id=sid, G=G, n=z.n, T7=T7[0], TO=TO[0], R=R[0], f=f[0], pmra=pm[0, 0], pmdec=pm[0, 1], ara=ac[0, 0], adec=ac[0, 1], eara=ea[0], eadec=ea[1], s=np.median(z.e))
    except Exception as e: return dict(source_id=sid, n=-1, err=str(e)[:80])


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    c = pd.read_parquet(D + "wb_cat.parquet", columns=["source_id1", "source_id2", "phot_g_mean_mag1", "phot_g_mean_mag2"]); G = pd.Series(np.r_[c.phot_g_mean_mag1, c.phot_g_mean_mag2], np.r_[c.source_id1, c.source_id2]); G = G[~G.index.duplicated()]
    have = [int(os.path.basename(f)[:-8]) for f in glob.glob(C.RAW + "/*.parquet")]; have = [h for h in have if h in G.index]; t = time.time()
    done = pd.read_parquet(D + "epstats.parquet") if os.path.exists(D + "epstats.parquet") and os.path.exists(FLOOR) and "fresh" not in sys.argv else pd.DataFrame(dict(source_id=pd.Series(dtype="int64"))); k = set(done.source_id); L = [(h, float(G[h])) for h in have if h not in k]
    with ProcessPoolExecutor(int(sys.argv[2])) as ex: d = pd.DataFrame(list(ex.map(one, L, chunksize=20)))
    d = pd.concat([done, d], ignore_index=True) if len(done) else d; d.to_parquet(D + "epstats.parquet"); print(len(L), "new", len(d), "total %.0fs" % (time.time() - t)); print(d.describe(percentiles=[.05, .5, .9, .99]).T.to_string())
