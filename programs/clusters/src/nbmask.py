"""Neighbour test. For a star and its transits: which transits have a catalogued neighbour (G < 19.5, up to 5 mag fainter) projecting into the window.
Along/across separations come from Gaia positions and the scan angle. Run as script: calibrates the box on real residuals of unflagged transits."""
import os, sys, glob, numpy as np, pandas as pd
from scipy.spatial import cKDTree
sys.path.insert(0, "programs/clusters/src"); import bhscan as B, fitlib as F
R = 3.0; _c = {}
def cat(cl):
    if cl not in _c:
        d = pd.read_parquet(f"data/clusters/nb/{cl}.parquet"); r0, d0 = d.ra.iloc[0], d.dec.median(); cd = np.cos(np.radians(d.dec.values))
        xy = np.c_[((d.ra.values - r0 + 180) % 360 - 180) * np.cos(np.radians(d0)) * 3600, (d.dec.values - d0) * 3600]
        _c[cl] = (cKDTree(xy), xy, d.phot_g_mean_mag.values, cd / np.cos(np.radians(d0)), pd.Series(np.arange(len(d)), index=d.source_id.values))
    return _c[cl]
def neigh(cl, sid):
    """dx (east), dy (north) in arcsec and dG of the neighbours within R; None if the star is not in the list."""
    T, xy, G, sc, ix = cat(cl)
    if sid not in ix.index: return None
    i = int(ix[sid]); j = np.array([k for k in T.query_ball_point(xy[i], R / min(sc[i], 1)) if k != i], int); return (xy[j, 0] - xy[i, 0]) * sc[i], xy[j, 1] - xy[i, 1], G[j] - G[i]
def sep(nb, th):
    dx, dy, dg = nb; s, c = np.sin(th)[:, None], np.cos(th)[:, None]; return np.abs(dx * s + dy * c), np.abs(dx * c - dy * s), dg[None, :] + 0 * s
def hit(nb, th, al=0.5, ac=2.0, dgmax=5):
    if nb is None or len(nb[0]) == 0: return np.zeros(len(th), bool)
    a, b, g = sep(nb, th); return ((a < al) & (b < ac) & (g < dgmax)).any(1)
if __name__ == "__main__":
    s = pd.read_parquet("data/clusters/stars.parquet").set_index("source_id"); s = s[s.mem]; O = []; r = np.random.default_rng(5)
    have = {os.path.basename(f)[:-8] for f in glob.glob("data/clusters/nb/*.parquet")}
    for f in r.permutation(glob.glob("data/clusters/ep/g1/*.parquet"))[:int(sys.argv[1])]:
        e = pd.read_parquet(f); e = e[e.source_id.isin(s.index)]
        for i, g in e.groupby("source_id"):
            if s.cluster[i] not in have or (~g.bl).sum() < 25: continue
            nb = neigh(s.cluster[i], i)
            if nb is None or len(nb[0]) == 0: continue
            t, th, fw, y, se = B.prep(g); w = 1 / se ** 2; pl = (1 / s.D[i] + B.ZP, B.EPLX); X = F.base(t, th, fw, 1); q = lambda k: F.lin(t[k], th[k], fw[k], y[k], w[k], 1, *pl)[1]
            k, sc = B.robust(t, th, fw, y, se, lambda k: y - X @ q(k)); res = (y - X @ q(k)) / se / sc; a, b, dg = sep(nb, th)
            # strength: the neighbour that would disturb most
            m = np.argmin(np.where((b < 2.5) & (dg < 5), a, 99), 1); z = np.arange(len(t)); u = np.where((b[z, m] < 2.5) & (dg[z, m] < 5), a[z, m], 99)
            O.append(pd.DataFrame(dict(res=res, al=u, ac=b[z, m], dg=dg[z, m], bl=g.bl.values, mp=g.mp.values)))
    d = pd.concat(O); d.to_parquet("data/clusters/nbcal.parquet"); d = d[~d.bl & ~d.mp]; q = lambda x: pd.Series(dict(n=len(x), mad=1.4826 * np.median(abs(x.res)), out=np.mean(abs(x.res) > 5)))
    print(d.groupby(pd.cut(d.al, [0, .1, .2, .3, .5, .7, 1, 1.5, 3, 100], right=False)).apply(q).round(4)); x = d[d.al < .7]; print(x.groupby(pd.cut(x.ac, [0, .5, 1, 1.4, 1.8, 2.5])).apply(q).round(4)); print(x.groupby(pd.cut(x.dg, [-9, -1, 0, 1, 2, 3, 4, 5])).apply(q).round(4))
