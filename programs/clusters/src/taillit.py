"""Round 9: published tail stars against my model track. Medians only, no numbers per side. For each star: offset from the nearest model stars in place, and in velocity (proper motion of the star minus that of the model at the same place)."""
import sys, numpy as np, pandas as pd; sys.path.insert(0, "programs/clusters/src"); import tail as T
from scipy.spatial import cKDTree
L = T.R + "lit/"
def tsv(f, col, tab=None):
    s = open(L + f, errors="replace").read()
    if tab: s = s[s.index("#Table\t" + tab):]; k = s.find("#Table\t", 10); s = s if k < 0 else s[:k]
    d = pd.read_csv(__import__("io").StringIO(s), sep="\t", comment="#", dtype=str).iloc[2:]; return pd.to_numeric(d[col].str.strip(), errors="coerce").dropna().astype("int64").values
S = {"Melotte_25 Roeser": ("Melotte_25", "621_L2.tsv", "Source", None), "Melotte_25 Meingast": ("Melotte_25", "621_L3.tsv", "Source", None), "Melotte_25 Jerabkova DR2": ("Melotte_25", "647_A137.tsv", "GaiaDR2", "J_A_A_647_A137_tableb1"), "Melotte_25 Jerabkova EDR3": ("Melotte_25", "647_A137.tsv", "GaiaEDR3", "J_A_A_647_A137_tableb2"), "NGC_2632 Roeser": ("NGC_2632", "627_A4.tsv", "Source", None), "Melotte_111 Fuernkranz": ("Melotte_111", "624_L11.tsv", "Source", "J_A_A_624_L11_coma_ber"), "Melotte_111 Tang": ("Melotte_111", "tang.tsv", None, "J_ApJ_877_12_table1")}
Z = np.load(T.R + "near.npz"); ID = Z["id"]; o = np.argsort(ID); sid = ID[o]; rng = np.random.default_rng(0)
def track(n, **kw):
    i = T.C.index[T.C.Name == n][0]; P = dict(T.PAR, **kw); return T.setup(i, 0., np.random.default_rng(1), P)
def compare(l, m, ids):
    j = np.clip(np.searchsorted(sid, ids), 0, len(sid) - 1); h = sid[j] == ids; w = o[j[h]]; e = T.near(); u, plx, pa, pb, G = e["u"][w].astype(float), e["plx"][w].astype(float), e["pa"][w], e["pd"][w], e["G"][w]; x = (T.place(u, plx) + T.SX[:, None] - m["s"][:3]).T * 1e3; r = np.sqrt((x**2).sum(1)); q = (r > 50) & (r < 200); D = 1e3 / plx
    ra, de, DM, ma, mb, _ = T.sky(m["S"]); X = m["X"].T; ok = np.isfinite(X[:, 0]) & (np.sqrt((X**2).sum(1)) > 30); t = cKDTree(X[ok]); dd, k = t.query(x[q], 25); off = x[q] - X[ok][k].mean(1); f = T.k * D[q] / 1e3; da, db = (pa[q] - ma[ok][k].mean(1)) * f, (pb[q] - mb[ok][k].mean(1)) * f; al = x[q] @ m["ev"]; sg = (m["C2"] if "C2" in m else 0)
    col = e["col"][w]; MG = G + 5 * np.log10(plx / 100) - .84 * m["av"]; seq = T._seq.ok(m["ag"], col - .42 * m["av"], MG, m["c"]) & (MG > 3) & (MG < m["lim"]); c0 = col - .42 * m["av"]; dq = MG - np.interp(c0, *T._seq.T[m["ag"]]); print("   cut by: MG<3 %.2f, MG>lim(%.1f) %.2f, colour>2.7 %.2f, colour<.3 or none %.2f, sequence %.2f" % ((MG[q] < 3).mean(), m["lim"], (MG[q] > m["lim"]).mean(), (c0[q] > 2.7).mean(), (c0[q] < .3).mean(), ((dq[q] < -1.1) | (dq[q] > .5)).mean()), "dMG quantiles", np.quantile(dq[q], [.05, .25, .5, .75, .95]).round(2)) if q.sum() else 0; print("%-26s matched %d of %d, 50-200 pc: %d; pass colour and G %.2f; nearest model star: median %.0f pc" % (l, h.sum(), len(ids), q.sum(), seq[q].mean(), np.median(dd[:, 0])))
    for a, b in ((-200, -100), (-100, -30), (30, 100), (100, 200)):
        z = (al > a) & (al < b)
        if z.sum() > 5: print("     along %4d to %4d: place offset (X,Y,Z) %s pc | velocity offset ra %.1f dec %.1f, scatter %.1f %.1f km/s" % (a, b, np.median(off[z], 0).round(0), np.median(da[z]), np.median(db[z]), *[np.subtract(*np.quantile(v[z], [.84, .16])) / 2 for v in (da, db)]))
    return q.sum()
if __name__ == "__main__":
    M = {}
    for l, (n, f, c, tab) in S.items():
        if c is None:
            s = open(L + f, errors="replace").read(); c = [x.split("\t")[1] for x in s[s.index("#Table\t" + tab):].split("\n") if x.startswith("#Column") and ("ource" in x.split("\t")[1] or "Gaia" in x.split("\t")[1])][0]
        M.setdefault(n, track(n)); compare(l, M[n], tsv(f, c, tab))
