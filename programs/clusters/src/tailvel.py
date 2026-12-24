"""Round 9: centre and space velocity of every cluster from its members in DR4 (proper motion, parallax, radial velocity where good): least squares for one common velocity, robust. -> data/clusters/r9/vel.parquet"""
import sys, numpy as np, pandas as pd; sys.path.insert(0, "programs/clusters/src"); import tail as T, ejorb as J
Z = np.load(T.R + "near.npz"); ID = Z["id"]; o = np.argsort(ID); sid = ID[o]; m = pd.read_parquet("data/clusters/r8/wdmem.parquet"); c = T.C; sel = c[(c.Type == "o") & (c.logAge50 > 7.9) & (c.dist50 < 800)]; m = m[m.ID.isin(sel.index) & (m.Prob > .5)]; j = np.clip(np.searchsorted(sid, m.source_id.values), 0, len(sid) - 1); m = m[sid[j] == m.source_id.values]; w = o[np.searchsorted(sid, m.source_id.values)]
for a in ("plx", "ep", "pa", "pd", "rv", "erv"): m[a] = Z[a][w].astype(float)
m[["ux", "uy", "uz"]] = Z["u"][w]; R = []
for i, d in m.groupby("ID"):
    if len(d) < 15: continue
    u = d[["ux", "uy", "uz"]].values; D0 = 1e3 / np.average(d.plx, weights=1 / (d.ep**2 + .02**2)); uc = np.median(u, 0); uc /= np.linalg.norm(uc); 
    D = D0 if D0 > 150 else 1e3 / d.plx.values                            # near clusters: own distance of each star
    for _ in range(5):                                                      # centre: members within the bound radius
        x = u * np.reshape(D * np.ones(len(d)), (-1, 1)); k = np.linalg.norm(x - uc * D0, axis=1) < max(1.5 * c.rJpc[i], 6)
        if k.sum() > 10: q = np.median(x[k], 0); uc = q / np.linalg.norm(q); D0 = np.linalg.norm(q) if D0 < 150 else D0
    ra, de = np.arctan2(u[:, 1], u[:, 0]), np.arcsin(u[:, 2]); p, q = np.c_[-np.sin(ra), np.cos(ra), 0 * ra], np.c_[-np.sin(de) * np.cos(ra), -np.sin(de) * np.sin(ra), np.cos(de)]; f = T.k * D / 1e3 * np.ones(len(d)); g = (d.rv.notna() & (d.erv < 3)).values & k; A = np.r_[p[k], q[k], u[g]]; y = np.r_[(d.pa.values * f)[k], (d.pd.values * f)[k], d.rv.values[g]]; s = np.r_[np.hypot(.6, d.ep.values * f)[k], np.hypot(.6, d.ep.values * f)[k], np.hypot(1.5, d.erv.values[g])]; W = np.ones(len(y))
    for _ in range(15): B = A * (W / s)[:, None]; v = np.linalg.lstsq(B, y * W / s, rcond=None)[0]; r = np.abs(y - A @ v) / s; W = np.sqrt(np.minimum(1, 2 / np.maximum(r, 1e-6)) * (r < 6))
    cov = np.linalg.inv(B.T @ B); gal = J.AG @ v; ev = np.sqrt(np.diag(J.AG @ cov @ J.AG.T)); x = J.AG @ (uc * D0); R.append((i, c.Name[i], D0, *x, *gal, *ev, int(k.sum()), int(g.sum()), c.dist50[i]))
r = pd.DataFrame(R, columns="ID Name D x y z U V W eU eV eW n nrv dist50".split()); r.to_parquet(T.R + "vel.parquet"); r["eT"] = np.sqrt(r.eU**2 + r.eV**2 + r.eW**2); print(len(r), "clusters; velocity error median", r.eT.median().round(2)); 
old = np.array([(J.cart(np.array([c.RA_ICRS[i]]), np.array([c.DE_ICRS[i]]), c.dist50[i] / 1e3, c.pmRA[i], c.pmDE[i], c.RV[i])[3:, 0] - T.SV) for i in r.ID]); r["d"] = np.sqrt(((r[["U", "V", "W"]].values - old)**2).sum(1)); print("change against the catalogue values: median, 90 percent", r.d.quantile([.5, .9]).round(2).tolist()); print(r[r.Name.isin(["Melotte_25", "Melotte_111", "NGC_2632", "Melotte_22", "NGC_752", "Blanco_1", "COIN-Gaia_13", "NGC_3532"])][["Name", "D", "dist50", "U", "V", "W", "eT", "d", "n", "nrv"]].round(2).to_string(index=False)); print("literature: Hyades 47.5 pc (-42.2, -19.0, -1.5); Praesepe 187 pc (-43.2, -20.5, -9.9); Coma Ber 86 pc (-2.4, -5.6, -0.6); Pleiades 135.5 pc (-6.7, -28.6, -14.2)")
