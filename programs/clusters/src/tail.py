"""Round 9: stars in the two tidal tails of open clusters, blinded.
Model: stars leave the cluster symmetrically at the two Lagrange points (rest in the turning frame plus an isotropic kick) and drift in the Galaxy plus the cluster's own pull. Stars are taken where the
model density in 5 dimensions (place, proper motion) is high; the field is counted at the same places with the proper motions shifted by 5 km/s in 8 directions. Sides are called A and B; which one leads is
drawn at random per cluster and kept in secret.npy (never printed)."""
import sys, os, json, glob, numpy as np, pandas as pd; sys.path.insert(0, "programs/clusters/src"); import ejorb as J
from scipy.spatial import cKDTree
R = "data/clusters/r9/"; O = "data/clusters/oc/"; k = J.k; R0, z0, U, V, W = J.SUN["new"]; SV = np.array([U, V, W]); SX = np.array([-R0, 0, z0]); AGT = J.AG.T
C = pd.read_parquet(O + "clusters.parquet").set_index("ID"); PAR = dict(kick=.6, posw=18., velw=1.5, shift=5., frac=.75, lo=50., hi=200., gmax=17.5, nsp=20000, pot="gala"); PAR.update(json.loads(os.environ.get("TAILPAR", "{}")))
def sky(s):
    """galactocentric states (kpc, km/s) to unit vector, distance (pc), proper motion times 4.74 (km/s at 1 kpc -> per kpc), radial velocity"""
    d = AGT @ (s[:3] - SX[:, None]); v = AGT @ (s[3:] - SV[:, None]); D = np.sqrt((d**2).sum(0)); u = d / D; ra, de = np.arctan2(u[1], u[0]), np.arcsin(u[2]); p = np.array([-np.sin(ra), np.cos(ra), 0 * ra]); q = np.array([-np.sin(de) * np.cos(ra), -np.sin(de) * np.sin(ra), np.cos(de)]); return ra, de, D * 1e3, (v * p).sum(0) / (k * D), (v * q).sum(0) / (k * D), (v * u).sum(0)
VEL = pd.read_parquet(R + "vel.parquet").set_index("ID") if os.path.exists(R + "vel.parquet") else None
def state(c):
    """centre and space velocity fitted to the members (tailvel.py)"""
    r = VEL.loc[c]; return np.r_[np.array([r.x, r.y, r.z]) / 1e3 + SX, np.array([r.U, r.V, r.W]) + SV][:, None]
def turn(s, a):
    c, n = np.cos(a), np.sin(a); M = np.array([[c, -n, 0], [n, c, 0], [0, 0, 1]]); return np.concatenate([M @ s[:3], M @ s[3:]])
def spray(s, M, rj, T, n, rng, kick, asym=0.):
    """asym 0: equal numbers. Returns states now, side (+1 leading) by place of release (inner point = +1)"""
    dt = 1.; t, tr = J.run(s, -T, dt, PAR["pot"]); tr = tr[::-1, :, 0]; nt = len(tr); rel = rng.integers(0, nt - 1, n); side = np.where(rng.random(n) < .5 * (1 + asym), 1, -1); X = np.full((6, n), np.nan); c = tr[rel].T; er = c[:3] / np.sqrt((c[:3]**2).sum(0)); om = np.cross(c[:3].T, c[3:].T).T / (c[:3]**2).sum(0); dx = -side * er * rj * 1e-3 * rng.uniform(1., 1.3, n); x0 = c[:3] + dx; v0 = c[3:] + np.cross(om.T, dx.T).T + rng.normal(0, kick * (M / 400)**(1 / 3), (3, n))
    x, v = x0.copy(), v0.copy(); b2 = (rj / 4e3)**2
    def acc(x, c): d = x - c[:, None]; return J.acc(x, PAR["pot"]) - J.G * M * J.K * d / ((d**2).sum(0) + b2)**1.5
    for i in range(nt - 1):
        w = rel <= i
        if not w.any(): continue
        a = acc(x[:, w], tr[i, :3]); vh = v[:, w] + a * dt / 2; xn = x[:, w] + vh * J.K * dt; x[:, w] = xn; v[:, w] = vh + acc(xn, tr[i + 1, :3]) * dt / 2
    return np.concatenate([x, v]), side
_near = None
def near():
    """all stars within 1 kpc; places from the source_id (level 12 pixel, 0.9 arcmin), order by pixel"""
    global _near
    if _near is None:
        _near = np.load(R + "near.npz"); assert len(_near["id"]) > 3.3e7; _near = {a: _near[a] for a in ("u", "plx", "ep", "pa", "pd", "G", "col") + (("id",) if PAR.get("mask") else ())}
        if PAR.get("mask"):                                                   # number of the known cluster or group of each star
            q = pd.read_parquet("data/clusters/r8/wdmem.parquet"); q = q[q.Prob > .3].drop_duplicates("source_id").set_index("source_id").ID; i = _near.pop("id"); o = np.isin(i, q.index.values); g = np.full(len(i), -1, "i4"); g[o] = q.reindex(i[o]).values; _near["own"] = g
    return _near
def place(u, plx): return (J.AG @ u.T) * (1. / plx)                          # kpc, heliocentric galactic
class Seq:
    """sequence of members in absolute G against colour, reddening removed, by age group"""
    def __init__(s):
        m = pd.read_parquet("data/clusters/r8/wdmem.parquet"); av = C.AV50.reindex(m.ID).values; s.m = m.assign(MG=m.Gm - 5 * np.log10(m.dist50 / 10) - .84 * av, c0=m.col - .42 * av, ag=np.digitize(m.logAge50, [7.6, 8, 8.5, 9])); s.T = {}
        for a in range(5): d = s.m[(s.m.ag == a) & (s.m.Prob > .7) & s.m.c0.between(.2, 4)]; b = (d.c0 / .1).round(); q = d.MG.groupby(b).agg(['median', 'size']); q = q[q['size'] >= 8]['median']; s.T[a] = (q.index.values * .1, q.values)
        d = s.m[s.m.Prob > .5]; dz = d.MG - np.concatenate([[np.interp(x, *s.T[a])] for x, a in zip(d.c0, d.ag)]); s.z = dz[d.MG.between(4, 9)].groupby(d.ID).median()
    def ok(s, a, c0, MG, c=None): d = MG - np.interp(c0, *s.T[a]) - (s.z.get(c, 0.) if c is not None else 0.); return (d > -1.1) & (d < .6) & (c0 > .3) & (c0 < min(3.8, s.T[a][0].max() + .05))
_seq = None
def setup(c, phi=0., rng=None, P=PAR, asym=0.):
    """model for cluster c, turned by phi about the Galactic axis (fake cluster)"""
    global _seq
    _seq = _seq or Seq(); r = C.loc[c]; s = turn(state(c), phi); ra, de, D, pa, pd_, rv = sky(s); D = D[0]; T = min(10**(r.logAge50 - 6), 600.); M = max(r.MassJ, 40.); S, side = spray(s, M, r.rJpc, T, P["nsp"] * 2, rng, P["kick"], asym)
    X = (S[:3] - s[:3]) * 1e3; ev = s[3:, 0] / np.linalg.norm(s[3:, 0]); av = r.AV50; mm = _seq.m[(_seq.m.ID == c)]; ag = int(np.digitize(r.logAge50, [7.6, 8, 8.5, 9])); lim = P["gmax"] - 5 * np.log10((D + 100) / 10) - .84 * av; L = mm.MG.values; L = L[(L > 3.) & (L < lim)]
    if len(L) < 15: L = _seq.m[(_seq.m.ag == ag) & _seq.m.MG.between(3., lim)].MG.values
    return dict(c=c, s=s, D=D, S=S, side=side, X=X, ev=ev, lim=lim, L=L, av=av, ag=ag, P=P, pm0=(pa[0], pd_[0]))
ERR = None
def sigma(G):
    global ERR
    if ERR is None: e = near(); b = np.digitize(e["G"][::50], np.arange(8, 18.1, .5)); ERR = np.array([np.median(e["ep"][::50][b == i]) if (b == i).sum() > 20 else .02 for i in range(22)])
    return ERR[np.digitize(G, np.arange(8, 18.1, .5))]
def observe(m, S, rng):
    """model stars as Gaia sees them: 5 coordinates (place in pc relative to the cluster, proper motion in km/s at the cluster distance), absolute magnitude"""
    ra, de, D, pa, pd_, _ = sky(S); MG = rng.choice(m["L"], len(D)); G = MG + 5 * np.log10(D / 10) + .84 * m["av"]; e = sigma(G); plx = 1e3 / D + rng.normal(0, 1, len(D)) * np.hypot(e, .015); pa = pa + rng.normal(0, 1, len(D)) * e; pd_ = pd_ + rng.normal(0, 1, len(D)) * e; u = np.c_[np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)]; good = plx > .9
    return coords(m, u, np.maximum(plx, .5), pa, pd_), good & (G < 17.9)
def coords(m, u, plx, pa, pd_): x = place(u, plx) + SX[:, None] - m["s"][:3]; f = k * m["D"] / 1e3; return np.c_[x.T * 1e3 / m["P"]["posw"], pa * f / m["P"]["velw"], pd_ * f / m["P"]["velw"]]
def count(m, rng, inject=None):
    P = m["P"]; n = P["nsp"]; Y, ok = observe(m, m["S"], rng); xyz = Y[:, :3] * P["posw"]; d = np.sqrt((xyz**2).sum(1)); rngok = ok & (d > P["lo"]) & (d < P["hi"]); half = np.arange(len(Y)) < n; t = cKDTree(Y[half & ok]); own = t.query_ball_point(Y[~half & rngok], 1., return_length=True); th = max(np.quantile(own, 1 - P["frac"]), 2); al = Y[:, :3] @ m["ev"]; sd = np.where(al > 0, 0, 1); hid = ~half; tot = [(hid & (np.sqrt((m["X"]**2).sum(0)) > P["lo"]) & (np.sqrt((m["X"]**2).sum(0)) < P["hi"]) & ((m["X"].T @ m["ev"] > 0) == (q == 0))).sum() for q in (0, 1)]; w = np.flatnonzero(~half & rngok)[own >= th]; comp = np.array([(sd[w] == q).sum() / max(tot[q], 1) for q in (0, 1)])
    e = near(); cu = (m["s"][:3, 0] - SX); cu = AGT @ (cu / np.linalg.norm(cu)); ang = np.arcsin(min(P["hi"] / m["D"] * 1.05, 1.)) if P["hi"] < .95 * m["D"] else np.pi; w = np.flatnonzero(e["u"] @ cu > np.cos(min(ang, np.pi))); plx = e["plx"][w]; w = w[(1e3 / plx > m["D"] - 1.1 * P["hi"]) & (1e3 / plx < m["D"] + 1.1 * P["hi"])]
    u, plx, pa, pb, G, col = e["u"][w], e["plx"][w].astype(float), e["pa"][w], e["pd"][w], e["G"][w], e["col"][w]; MG = G + 5 * np.log10(plx / 100) - .84 * m["av"]; oth = np.isin(e["own"][w], (-1, m["c"])) if P.get("mask") else True; q = oth & (MG > 3.) & (MG < m["lim"]) & _seq.ok(m["ag"], col - .42 * m["av"], MG, m["c"]); Z = coords(m, u[q], plx[q], pa[q], pb[q])
    if inject is not None: Z = np.concatenate([Z, inject])
    dd = np.sqrt((Z[:, :3]**2).sum(1)) * P["posw"]; Z = Z[(dd > P["lo"]) & (dd < P["hi"])]; near5 = lambda Z: t.query_ball_point(Z, 1., return_length=True, workers=1) >= th; N = []
    for a in [None] + list(np.arange(8) * np.pi / 4):
        Q = Z.copy()
        if a is not None: Q[:, 3] += P["shift"] / P["velw"] * np.cos(a); Q[:, 4] += P["shift"] / P["velw"] * np.sin(a)
        lo, hi = t.mins - 1, t.maxes + 1; i = ((Q > lo) & (Q < hi)).all(1); Q = Q[i]; h = near5(Q); s = Q[:, :3] @ m["ev"] > 0; N.append([(h & s).sum(), (h & ~s).sum()])
    N = np.array(N); return dict(N=N[0], B=N[1:].mean(0), Bsd=N[1:].std(0, ddof=1), comp=comp, th=int(th), stars=int(q.sum()))
def build():
    """file by file into preallocated arrays (little memory); refuses an incomplete download"""
    import healpy as hp, pyarrow.parquet as pq
    F = sorted(glob.glob(R + "near/*.parquet")); assert "DONE" in open(R + "near.log").read() and len(F) == 2813, len(F); n = sum(pq.ParquetFile(f).metadata.num_rows for f in F); A = {a: np.empty(n, "f4") for a in ("plx", "ep", "pa", "pd", "G", "col", "rv", "erv")}; A["id"] = np.empty(n, "i8"); A["u"] = np.empty((n, 3), "f4"); i = 0
    for f in F:
        d = pd.read_parquet(f); j = i + len(d)
        if j == i: continue
        b = d.tentative_parallax_bias.values; A["plx"][i:j] = d.parallax.values - np.where(np.isfinite(b), b, -.04); A["id"][i:j] = d.source_id.values; A["u"][i:j] = np.array(hp.pix2vec(4096, d.source_id.values >> 35, nest=True)).T
        for a, c in (("ep", "parallax_error"), ("pa", "pmra"), ("pd", "pmdec"), ("G", "phot_g_mean_mag"), ("rv", "radial_velocity"), ("erv", "radial_velocity_error")): A[a][i:j] = d[c].values
        A["col"][i:j] = np.nan_to_num(d.bp_rp.values, nan=-9); i = j
    assert i == n; np.savez(R + "near_new.npz", **A); os.replace(R + "near_new.npz", R + "near.npz"); print("files", len(F), "stars", n, "DONE")
if __name__ == "__main__" and sys.argv[1] == "build": build()
