"""Light test with the full family of companions. Zero point: quiet single stars (quiet.py). For each star: likelihood of its J H Ks W1 W2 photometry if the companion is dark, a single dwarf, a pair of dwarfs of any ratio, or a white dwarf + dwarf, given the measured pull.
`Zero` predicts G - X of a single star from its (BP-RP)0, M_G, [M/H], A0. A hypothesis is tested by SUBTRACTING its light from all bands and asking whether the rest is a normal single star."""
import sys, os, warnings, joblib, numpy as np, pandas as pd; warnings.filterwarnings("ignore"); sys.path[:0] = ["programs/dynamics", "."]
from sklearn.pipeline import make_pipeline; from sklearn.preprocessing import SplineTransformer, PolynomialFeatures, StandardScaler; from sklearn.linear_model import Ridge
import mlr
O = "data/dynamics/light/"; BN = ["j_m", "h_m", "k_m", "w1mpro", "w2mpro"]; SG = ["j_msigcom", "h_msigcom", "k_msigcom", "w1sigmpro", "w2sigmpro"]
def sed():
    """absolute G BP RP J H K W1 W2 of dwarfs against mass"""
    T = []; H = None
    for l in open("data/dynamics/mamajek.txt"):
        w = l.split()
        if l.startswith("#SpT") and H is None: H = w
        if H and len(w) == len(H) and w[0].endswith("V") and w[0][0] in "FGKML":
            z = dict(zip(H, w))
            try: g, br, gr, j, jh, hk, kw, ww = (float(z[k]) for k in ("M_G", "Bp-Rp", "G-Rp", "M_J", "J-H", "H-Ks", "Ks-W1", "W1-W2"))
            except ValueError: continue
            T.append((g, g - gr + br, g - gr, j, j - jh, j - jh - hk, j - jh - hk - kw, j - jh - hk - kw - ww))
    T = np.array(T); T = T[np.argsort(T[:, 0])]; T = T[T[:, 0] < 15.5]; m = mlr.mass(T[:, 0]); i = np.argsort(m); return m[i], T[i]
MS, TS = sed(); absmag = lambda m: np.stack([np.interp(m, MS, TS[:, k]) for k in range(8)], -1)
def clean(d):
    """apparent magnitudes [G BP RP J H K W1 W2] with bad bands set to nan, and errors"""
    d = d.copy(); f = lambda c: d[c].astype(str); ok2 = (d.tsep < 1) & (f("cc_flg").str.zfill(3) == "000"); okw = (d.wsep < 1.2) & d.w1mpro.gt(8.2) & d.w1sat.fillna(1).lt(.05) & d.ext_flg.fillna(9).eq(0); cc = d.cc_flags.astype(str).str.replace(".0", "", regex=False).str.zfill(4)
    m = np.full((len(d), 8), np.nan); m[:, 0], m[:, 1], m[:, 2] = d.phot_g_mean_mag, d.phot_bp_mean_mag, d.phot_rp_mean_mag; s = np.zeros((len(d), 5))
    for k, (b, e) in enumerate(zip(BN, SG)):
        g = (ok2 & (f("tq").str[k] == "A")) if k < 3 else (okw & (cc.str[k - 3] == "0") & (d[e] < .1)); m[:, 3 + k] = d[b].where(g); s[:, k] = np.maximum(d[e].fillna(1), .015 if k < 3 else .02)
    return m, s
EC = np.array([.83, 1.08, .63, .28, .18, .115, .065, .05])      # extinction in the eight bands per A0 (approximate; only the change with A0 matters, the regression has A0 as a feature)
def feat(m, plx, d): A0 = d.azero_gspphot.fillna(0).clip(0).values; mh = d.mh_gspphot.fillna(0).clip(-1.2, .5).values; a = A0[(...,) + (None,) * (m.ndim - 2)] if m.ndim > 2 else A0; M = mh[(...,) + (None,) * (m.ndim - 2)] if m.ndim > 2 else mh; p = plx[(...,) + (None,) * (m.ndim - 2)] if m.ndim > 2 else plx; return np.stack(np.broadcast_arrays(m[..., 1] - m[..., 2] - .42 * a, m[..., 0] + 5 * np.log10(p) - 10 - .83 * a, M, a), -1)
from scipy.spatial import cKDTree; SC = np.array([.04, .3, .2, .15])
LO, HI = np.array([.45, 2.6, -1.2, 0]), np.array([3.0, 12.4, .5, 2.0])
V = os.environ.get("FEAT", "A"); VT = "" if V == "A" else "_B"
if V == "B":      # no GSP-Phot parameters: observed colour, M_G, distance, height above the plane (extinction and metallicity enter only through these)
    def feat(m, plx, d): e = lambda x: x[(...,) + (None,) * (m.ndim - 2)] if m.ndim > 2 else x; p = e(plx); return np.stack(np.broadcast_arrays(m[..., 1] - m[..., 2], m[..., 0] + 5 * np.log10(p) - 10, np.log10(1000 / p), e(np.abs(np.sin(np.radians(d.b.values))))), -1)
    LO, HI, SC = np.array([.5, 2.6, 1.7, 0]), np.array([3.1, 12.8, 3.3, 1]), np.array([.04, .3, .15, .25])
class Zero:
    def __init__(s, q):
        m, e = clean(q); x = np.clip(feat(m, q.parallax.values, q), LO, HI); s.p = []; R = np.full((len(q), 5), np.nan)
        for k in range(5):
            y = m[:, 0] - m[:, 3 + k]; g = np.isfinite(y)
            for it in range(3): p = make_pipeline(SplineTransformer(n_knots=9, degree=3, include_bias=False), StandardScaler(), PolynomialFeatures(2, include_bias=False), Ridge(3.)); p.fit(x[g][:60000], y[g][:60000]); r = y - p.predict(x); g = np.isfinite(y) & (np.abs(r - np.nanmedian(r[g])) < 4 * 1.4826 * np.nanmedian(np.abs(r[g] - np.nanmedian(r[g])))) if it < 2 else g
            s.p.append(p); R[:, k] = r
        s.t, s.kr = [], []
        for k in range(5): g = np.isfinite(R[:, k]); g &= np.abs(np.nan_to_num(R[:, k]) - np.nanmedian(R[:, k])) < .12; t = cKDTree(x[g] / SC); s.t.append(t); s.kr.append(R[g, k]); R[:, k] -= R[g, k][t.query(x / SC, k=61)[1][:, 1:]].mean(1)      # local zero point: 60 nearest quiet stars
        b = (e < np.array([.026, .03, .026, .026, .026])).all(1) & np.isfinite(R).all(1); r = R[b]; md = np.zeros(5) * np.median(r, 0); w = (np.abs(r - md) < 4 * 1.4826 * np.median(np.abs(r - md), 0)).all(1); s.md = md; s.C = np.cov(r[w].T) - np.diag((e[b][w]**2).mean(0)) * .5; s.n = w.sum()
        v, U = np.linalg.eigh(s.C); s.C = U @ np.diag(np.maximum(v, 2.5e-5)) @ U.T
    def res(s, m, plx, d): x = np.clip(feat(m, plx, d), LO, HI); sh = x.shape[:-1]; x = x.reshape(-1, 4); f = np.stack([np.concatenate([p.predict(x[i:i + 40000]) for i in range(0, len(x), 40000)]) + k[t.query(x / SC, k=60)[1]].mean(1) for p, t, k in zip(s.p, s.t, s.kr)], -1).reshape(sh + (5,)); return m[..., :1] - m[..., 3:] - f - s.md
def lnL(r, e, C, eps=.03, wide=.12):
    """outlier-tolerant Gaussian likelihood of residuals r (..., 5) with nan for missing bands"""
    n = len(r); sh = r.shape[1:-1]; out = np.zeros((n,) + sh)
    for i in range(n):
        k = np.isfinite(r[i].reshape(-1, 5)[0]); v = r[i].reshape(-1, 5)[:, k]
        if not k.any(): continue
        c = C[np.ix_(k, k)] + np.diag(e[i, k]**2); f = lambda c: -.5 * np.einsum("ij,ij->i", v @ np.linalg.inv(c), v) - .5 * np.linalg.slogdet(c)[1]; out[i] = np.logaddexp(np.log(1 - eps) + f(c), np.log(eps) + f(c + np.eye(k.sum()) * wide**2)).reshape(sh)
    return out
def Apull(M1, m2, l): M = M1 + m2; return (m2 / M - l / (1 + l)) * M**(1 / 3)
SM = np.arange(.12, 1.01, .04); PA, PB = np.array([(a, b) for a in np.arange(.12, .96, .06) for b in np.arange(.12, a + 1e-6, .06)]).T; WR = np.arange(.12, .86, .04); WW = np.arange(.45, 1.21, .025); pw = np.exp(-.5 * ((WW - .6) / .05)**2) / .05 + .25 * np.exp(-(WW - .6) / .25) * (WW > .6) + .3 * (WW < .56); pw /= pw.sum()
def family(d, Z, A, sA, plx, M1, chunk=400):
    """ln likelihood of the photometry under dark, s, p, w, given the pull A; reach = how well each family can make the pull at all; plus the best red dwarf light"""
    m, e = clean(d); out = []
    cf = [10**(-.4 * absmag(SM)), 10**(-.4 * absmag(PA)) + 10**(-.4 * absmag(PB)), 10**(-.4 * absmag(WR))]; F = np.concatenate(cf); n1, n2 = len(SM), len(SM) + len(PA)
    for i in range(0, len(d), chunk):
        s = slice(i, i + chunk); D = d.iloc[s]; mm, ee, p, a, sa, h = m[s], e[s], plx[s], A[s], sA[s], M1[s]; A0 = D.azero_gspphot.fillna(0).clip(0).values
        f0 = 10**(-.4 * (mm - (5 * np.log10(100 / p) - 0)[:, None] + 0 - EC * A0[:, None])); f0 = 10**(-.4 * (mm + 5 * np.log10(p)[:, None] - 10 - EC * A0[:, None])); g = f0[:, None, :] - F[None]; bad = (np.nan_to_num(g, nan=1) <= .15 * np.nan_to_num(f0, nan=1)[:, None, :]).any(-1); g = np.where(g > 0, g, np.nan); mh = -2.5 * np.log10(g) - 5 * np.log10(p)[:, None, None] + 10 + EC * A0[:, None, None]; mh = np.where(np.isfinite(mm)[:, None, :], np.where(np.isfinite(mh), mh, 30.), np.nan)
        L0 = lnL(Z.res(mm, p, D)[:, None], ee, Z.C)[:, 0]; L = lnL(Z.res(np.where(np.isfinite(mh), mh, np.nan), p, D), ee, Z.C); L[bad] = -200; l = F[None, :, 0] / np.where(g[..., 0] > 0, g[..., 0], np.nan); MG = mh[..., 0] + 5 * np.log10(p)[:, None] - 10 - EC[0] * A0[:, None]; H = h[:, None] * mlr.mass(np.nan_to_num(MG, nan=12.).ravel()).reshape(MG.shape) / mlr.mass(mm[:, 0] + 5 * np.log10(p) - 10 - EC[0] * A0)[:, None]
        if "fluxratio" in D:      # flux ratio of DR4 (velocities against astrometry), where it is measured
            fr = D.fluxratio.values; ef = np.maximum((D.fluxratio_upper - D.fluxratio_lower).values / 2, .02); g_ = np.isfinite(fr) & np.isfinite(ef) & (ef < .2); n_ = lambda f: np.logaddexp(np.log(.95) - .5 * ((fr - f) / ef)**2, np.log(.05) - .5 * ((fr - f) / (ef + .3))**2); L0 = L0 + np.where(g_, n_(0.), 0); L = L + np.where(g_[:, None], np.nan_to_num(np.stack([n_(l[:, j]) for j in range(l.shape[1])], 1), nan=-50), 0)
        nA = lambda x: np.nan_to_num(np.exp(-.5 * ((x - a.reshape((-1,) + (1,) * (x.ndim - 1))) / sa.reshape((-1,) + (1,) * (x.ndim - 1)))**2)) + 1e-30
        ws = nA(Apull(H[:, :n1], SM, l[:, :n1])); wp = nA(Apull(H[:, n1:n2], PA + PB, l[:, n1:n2])); ww = (nA(Apull(H[:, n2:, None], WR[None, :, None] + WW, l[:, n2:, None])) * pw).sum(-1); ev = lambda w, q: np.log((w * np.exp(q - q.max(1, keepdims=True))).sum(1) / w.sum(1)) + q.max(1)
        out.append(np.c_[L0, ev(ws, L[:, :n1]), ev(wp, L[:, n1:n2]), ev(ww, L[:, n2:]), ws.max(1), wp.max(1), ww.max(1) / pw.max()])
    return np.concatenate(out)
def share(T, reach=.01, n=400, it=300, fam=(0, 1, 2, 3)):
    """EM for the shares of dark, s, p, w in a group; families that cannot make the pull of a star are out for that star. Bootstrap errors."""
    L = T[:, list(fam)].copy(); [L.__setitem__((T[:, 3 + k] < reach, j), -300) for j, k in enumerate(fam) if k]; g = np.random.default_rng(2)
    def em(q): q = np.exp(q - q.max(1, keepdims=True)); f = np.ones(q.shape[1]) / q.shape[1]; [f := (q * f / (q * f).sum(1, keepdims=True)).mean(0) for _ in range(it)]; return f
    f = em(L); b = np.array([em(L[g.integers(0, len(L), len(L))]) for _ in range(n)]) if n else None; p = np.exp(L - L.max(1, keepdims=True)) * f; return f, b, p[:, 0] / p.sum(1)
def add_light(d, mr, plx):
    """injection: the light of a dwarf of mass mr (or a list of two) added to the photometry of quiet stars"""
    d = d.copy(); A0 = d.azero_gspphot.fillna(0).clip(0).values; l = sum(10**(-.4 * (absmag(np.asarray(x)) + EC * A0[:, None] - 5 * np.log10(plx)[:, None] + 10)) for x in (mr if isinstance(mr, list) else [mr]))
    for k, c in enumerate(["phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag"] + BN): d[c] = -2.5 * np.log10(10**(-.4 * d[c]) + l[:, k])
    return d
if __name__ == "__main__":
    q = pd.read_parquet(O + "quiet.parquet"); q = q[q.azero_gspphot.notna() & q.mh_gspphot.notna() & (q.azero_gspphot < 2)].sample(frac=1, random_state=4).reset_index(drop=True); n = int(.8 * len(q)); import lightfam; Z = lightfam.Zero(q[:n]); joblib.dump(Z, O + f"zero{VT}.joblib"); t = q[n:].reset_index(drop=True); t.to_parquet(O + "quiet_test.parquet"); m, e = clean(t); r = Z.res(m, t.parallax.values, t); print(len(q), "quiet stars, covariance from", Z.n, "| intrinsic scatter J H K W1 W2", np.sqrt(np.diag(Z.C)).round(3)); print("correlation\n", (Z.C / np.sqrt(np.outer(np.diag(Z.C), np.diag(Z.C)))).round(2))
    for lo, hi in ((8, 12), (12, 14), (14, 15), (15, 16), (16, 17.8)): k = t.phot_g_mean_mag.between(lo, hi); print(f"held out, G {lo}-{hi}: {k.sum()}", "median", np.nanmedian(r[k], 0).round(4), "scatter", (1.4826 * np.nanmedian(np.abs(r[k] - np.nanmedian(r[k], 0)), 0)).round(3))
