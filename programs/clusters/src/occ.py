"""Round 11: tails of open clusters with DR4 positions, motions and speeds. Shared code: catalogue, cluster frame, tube from the N-body models, field from other velocities.
Counting in the tube at the cluster's OWN velocity is only done by count(..., opened=True)."""
import sys, os, glob, numpy as np, pandas as pd; sys.path.insert(0, "programs/clusters/src"); import ocnb as B
O = "data/clusters/r12/"; K = 4.740470464; KM = B.KM; F = "source_id ra dec parallax parallax_error pmra pmra_error pmdec pmdec_error phot_g_mean_mag phot_bp_mean_mag phot_rp_mean_mag radial_velocity radial_velocity_error ruwe".split()
def catalogue(full=False):
    """stars with a speed nearer than 625 pc; double stars without parallax in gaia_source take it from the nss tables. Place (pc) and velocity (km/s) in the Galaxy"""
    f = O + "cat.parquet"
    if not os.path.exists(f):
        n = pd.read_parquet(O + "nss.parquet").set_index("source_id"); R = []
        for s in sorted(glob.glob(O + "rv/s*.parquet")):
            d = pd.read_parquet(s, columns=F); k = d.parallax.isna().values; d["double"] = k; j = d.source_id[k]; m = n.reindex(j)
            for c in "ra dec parallax parallax_error pmra pmra_error pmdec pmdec_error".split(): d.loc[k, c] = np.where(m[c].notna().values, m[c].values, d.loc[k, c].values)
            d = d[(d.parallax > 1.6) & (d.parallax_error < .05 * d.parallax)].reset_index(drop=True)
            a, e = np.radians(d.ra.values), np.radians(d.dec.values); r = np.stack([np.cos(e) * np.cos(a), np.cos(e) * np.sin(a), np.sin(e)], 1); p = np.stack([-np.sin(a), np.cos(a), 0 * a], 1); q = np.stack([-np.sin(e) * np.cos(a), -np.sin(e) * np.sin(a), np.cos(e)], 1); D = 1000 / d.parallax.values
            X = r @ B.AG.T * D[:, None] + B.SX; V = (r * d.radial_velocity.values[:, None] + K * D[:, None] / 1000 * (p * d.pmra.values[:, None] + q * d.pmdec.values[:, None])) @ B.AG.T + B.SV / KM; u = r @ B.AG.T; T = V - B.SV / KM; T = T - (T * u).sum(1)[:, None] * u
            o = d[["source_id", "ra", "dec", "double"]].copy()
            for i, c in enumerate("xyz"): o[c], o["v" + c], o["u" + c], o["t" + c] = X[:, i].astype("f4"), V[:, i].astype("f4"), u[:, i].astype("f4"), T[:, i].astype("f4")       # u: line of sight, t: velocity on the sky
            o["dist"] = D; o["G"] = d.phot_g_mean_mag; o["MG"] = d.phot_g_mean_mag + 5 - 5 * np.log10(D); o["epm"] = K * D / 1000 * np.hypot(d.pmra_error, d.pmdec_error) / 1.414; o["ed"] = D * d.parallax_error / d.parallax; o["col"] = d.phot_bp_mean_mag - d.phot_rp_mean_mag
            for c in ("radial_velocity", "radial_velocity_error", "ruwe"): o[c] = d[c]
            for c in o.columns:
                if o[c].dtype == "f8" and c not in ("ra", "dec"): o[c] = o[c].astype("f4")
            R.append(o)
        pd.concat(R, ignore_index=True).to_parquet(f)
    return pd.read_parquet(f, columns=None if full else "x y z vx vy vz ux uy uz tx ty tz dist G MG epm ed radial_velocity_error double".split())
def axes(c, vc): r = np.array([c[0], c[1], 0]) / np.hypot(c[0], c[1]); y = np.cross(r, [0, 0, 1.]); y *= np.sign(y @ vc); return np.stack([r, y, [0, 0, 1.]])                        # outward, with the rotation, up
def center(d, n):
    """place and velocity of the core: stars within 8 pc and 4 km/s of the catalogue value"""
    c, v = B.cat(n); v = v / KM; X, V = d[["x", "y", "z"]].values, d[["vx", "vy", "vz"]].values; w = d.radial_velocity_error.values < 2; j = np.flatnonzero(((X - c)**2).sum(1) < 60**2); X, V, w = X[j].astype("f8"), V[j].astype("f8"), w[j]
    for rc, vr in ((15, 6), (8, 4), (8, 2.5), (8, 2.5)): k = w & (((X - c)**2).sum(1) < rc**2 + (0 if rc < 10 else 400)) & (((V - v)**2).sum(1) < vr * vr); c, v = np.median(X[k], 0), np.median(V[k], 0)
    return c, v, k.sum()
def tube(n, law="newton", tag=""):
    """middle line of the tails in the models as functions of y (along the rotation): place r, z and velocity, scatter; both tails share one curve"""
    P = []
    for f in sorted(glob.glob(O + "nb/%s%s_%s_*.npz" % (n, tag, law))): z = np.load(f); A = axes(z["c"], z["vc"]); P.append(np.c_[(z["x"] - z["c"]) @ A.T, (z["v"] - z["vc"]) @ A.T / KM, z["m"]])
    P = np.concatenate(P); y = P[:, 1]; k = (np.linalg.norm(P[:, :3], axis=1) > 20) & (np.abs(y) < 320); H = lambda y: np.stack([np.ones_like(y), y / 100, (y / 100)**2, (y / 100)**3], 1); C = {}; j = [0, 2, 3, 4, 5]; g = k.copy()
    for _ in range(6): W = np.linalg.lstsq(H(y[g]), P[g][:, j], rcond=None)[0]; r = P[:, j] - H(y) @ W; s = 1.4826 * np.median(np.abs(r[g]), 0); g = k & (np.abs(r) < 4 * s).all(1)
    return dict(W=W, H=H, s=np.maximum(np.std(r[g], 0), [8, 8, .5, .5, .5]), kept=g.sum() / k.sum(), P=P)
class Cluster:
    def __init__(s, d, n, law="newton", tag=""):
        s.n = n; s.c, s.v, s.ncore = center(d, n); s.A = axes(s.c, s.v); s.T = tube(n, law, tag); X = (d[["x", "y", "z"]].values - s.c); k = (X**2).sum(1) < 330**2; s.d = d[k].reset_index(drop=True); s.X = X[k] @ s.A.T; s.U = (s.d[["vx", "vy", "vz"]].values - s.v) @ s.A.T; s.R = np.linalg.norm(s.X, axis=1)
        s.tubevals()
    def tubevals(s):
        y = np.clip(s.X[:, 1], -330, 330); t = s.T["H"](y) @ s.T["W"]
        s.los = s.d[["ux", "uy", "uz"]].values @ s.A.T; e = s.T["s"]; Z = s.X[:, [0, 2]] - t[:, :2]; l2 = s.los[:, [0, 2]]; C = np.zeros((len(y), 2, 2)); C[:, 0, 0], C[:, 1, 1] = e[0]**2, e[1]**2; C += l2[:, :, None] * l2[:, None, :] * (s.d.ed.values**2)[:, None, None]; s.sp = np.einsum("ij,ijk,ik->i", Z, np.linalg.inv(C), Z)
        C = np.zeros((len(y), 3, 3)); C[:, [0, 1, 2], [0, 1, 2]] = e[2:]**2 + .25; C += s.los[:, :, None] * s.los[:, None, :] * (s.d.radial_velocity_error.values**2)[:, None, None]; tv = s.d[["tx", "ty", "tz"]].values @ s.A.T / s.d.dist.values[:, None]; C += tv[:, :, None] * tv[:, None, :] * (s.d.ed.values**2)[:, None, None]; C[:, [0, 1, 2], [0, 1, 2]] += (s.d.epm.values**2)[:, None]; s.iC = np.linalg.inv(C); s.D = s.U - t[:, 2:]; s.side = np.where(s.X[:, 1] > 0, 1, -1)
    def vel(s, off=(0., 0, 0)): z = s.D - np.asarray(off); return np.einsum("ij,ijk,ik->i", z, s.iC, z)
    def cut(s, MG, a=50, b=200, erv=5., sp=9.21): return (s.d.MG.values < MG) & (s.R > a) & (s.R < b) & (s.sp < sp) & (s.d.radial_velocity_error.values < erv)
    def offsets(s): i = np.arange(37) + .5; ph = np.arccos(1 - 2 * i / 37); th = np.pi * (1 + 5**.5) * i; u = np.stack([np.cos(th) * np.sin(ph), np.sin(th) * np.sin(ph), np.cos(ph)], 1); return np.concatenate([u * 9, u * 15])
    def field(s, k, vlim=11.34, about=(0., 0, 0)):
        """expected field stars in the tube at the cluster velocity, each side: log-quadratic surface through the counts at 74 other velocities (9 and 15 km/s away; none nearer than 6 km/s to the cluster)"""
        from scipy.optimize import minimize; Q = s.offsets(); Q = Q[np.linalg.norm(Q + np.asarray(about), axis=1) > 6]; o = {}
        for sd in (1, -1):
            j = k & (s.side == sd); D, iC = s.D[j], s.iC[j]; n = np.array([(np.einsum("ij,ijk,ik->i", D - q, iC, D - q) < vlim).sum() for q in Q + np.asarray(about)]); q = Q / 10; H = np.c_[np.ones(len(q)), q, q * q, q[:, 0] * q[:, 1], q[:, 0] * q[:, 2], q[:, 1] * q[:, 2]]; nl = lambda t: (np.exp(np.clip(H @ t, -20, 12)) - n * (H @ t)).sum() + .02 * (t[1:]**2).sum(); t = minimize(nl, np.r_[np.log(n.mean() + .1), np.zeros(9)], method="BFGS").x; m = np.exp(H @ t); o[sd] = (np.exp(t[0]), n.mean(), max(1., ((n - m)**2 / np.maximum(m, .3)).sum() / (len(n) - 10)))
        return o
    def count(s, MG, a=50, b=200, opened=False, mask=None, **kw):
        assert opened, "tails are closed"; k = (s.cut(MG, a, b, **kw) if mask is None else mask) & (s.vel() < 11.34); return (k & (s.side > 0)).sum(), (k & (s.side < 0)).sum()
