"""Round 6: velocities of cluster stars relative to their cluster, from own DR4 fits (wide membership window). Prints counts and errors only, no velocity. -> data/clusters/r6/stars.parquet, clu.parquet"""
import sys, os, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src", "programs/allsky"]; import ocbhfore as F, ocsel as S
K = 4.740470463; O = "data/clusters/r6/"; c, m = F.sample(); m = m.rename(columns={"GaiaDR3": "source_id"}); R, C = [], []
for q in c.itertuples():
    f = f"data/clusters/oc/sel/{int(q.ID)}.parquet"
    if not os.path.exists(f): C.append(dict(ID=q.ID, why="no own selection")); continue
    d = pd.read_parquet(f); d = d[(d.role == 1)].drop_duplicates("source_id").reset_index(drop=True); pc = q.dist50 * np.radians(1)
    X = (d.ra0 - q.RA_ICRS).to_numpy() * np.cos(np.radians(d.dec0)) * pc; Y = (d.dec0 - q.DE_ICRS).to_numpy() * pc; X, Y = np.asarray(X), np.asarray(Y); a = q.r50pc; x0 = y0 = 0.
    for _ in range(50): k = np.hypot(X - x0, Y - y0) < a; x1, y1 = X[k].mean(), Y[k].mean(); st = np.hypot(x1 - x0, y1 - y0); x0, y0 = x1, y1
    r = np.hypot(X - x0, Y - y0); nin = int((r < a).sum()); ex, ey = S.expect(q, d); vx, vy = (K * q.dist50 / 1000 * (d.pmra - ex)).to_numpy(), (K * q.dist50 / 1000 * (d.pmdec - ey)).to_numpy(); e = np.asarray(np.hypot(.55 * d.e * K * q.dist50 / 1000, .02)); k = (r < 6 * a) & np.isfinite(vx + vy) & (e < .3)
    k, r = np.asarray(k), np.asarray(r); w = 1 / (e ** 2 + .3 ** 2); u = k & (r > .5 * a); A = np.c_[np.ones(len(d)), X - x0, Y - y0]; co, co0 = [], []
    for v in (vx, vy):                                                       # robust linear field: Cauchy weights, scale 0.3 km/s
        p = np.zeros(3); p[0] = np.median(v[u])
        for _ in range(60): g = w / (1 + ((v - A @ p) / .4) ** 2) * u; p = np.linalg.solve((A * g[:, None]).T @ A + np.diag([1e-9, 40., 40.]), (A * g[:, None]).T @ v)
        co.append(p); g0 = np.median(v[k & (r < 2)])
        for _ in range(60): gg = w / (1 + ((v - g0) / .4) ** 2) * (k & (r < 2)); g0 = (gg * v).sum() / gg.sum()
        co0.append(g0)
    ux, uy = vx - co0[0], vy - co0[1]; vx, vy = vx - A @ co[0], vy - A @ co[1]; b = np.array([q.pmRA, q.pmDE]); vt = K * np.hypot(*b) * q.dist50 / 1000; b = b / np.hypot(*b); R.append(pd.DataFrame(dict(ID=q.ID, source_id=d.source_id, g=d.g, nueff=d.nueff, MG=d.MG, c0=d.c0, cls=d.cls, R=r / a, th=np.arctan2(Y - y0, X - x0), vb=vx * b[0] + vy * b[1], vp=-vx * b[1] + vy * b[0], ub=ux * b[0] + uy * b[1], up=-ux * b[1] + uy * b[0], hasrv=bool(np.isfinite(q.RV) and q.n_RV >= 5), e=e, c5n=d.c5 / d.nt, plxoff=d.dplx, eplx=d.e, a=a, M=q.MassJ, zk=vt * a / q.dist50))[k])
    C.append(dict(ID=q.ID, name=q.Name, why="", n=int(k.sum()), nin=nin, a=a, M=q.MassJ, dist=q.dist50, age=q.logAge50, off=np.hypot(x0, y0) / a, e=np.median(e[k]), zk=vt * a / q.dist50, r50=a, AV=q.AV50))
R, C = pd.concat(R, ignore_index=True), pd.DataFrame(C); R.to_parquet(O + "stars.parquet"); C.to_parquet(O + "clu.parquet"); print(C.why.value_counts().to_dict(), "stars", len(R), "inside 0.25 a", (R.R < .25).sum(), "inside a", (R.R < 1).sum()); print(C[["n", "nin", "a", "M", "dist", "age", "off", "e", "zk"]].describe(percentiles=[.1, .5, .9]).round(3).to_string())
