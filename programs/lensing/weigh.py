"""Mass of a nearby star from the shift it causes in a background star.
rank: forecast error of the lens mass for every pair -> data/lensing/weigh/rank.parquet.  fit(...): the measurement, one linear parameter (mass) on top of five.
Lens minus source D(t) comes from the catalogue; shift = -8.144 M (plx_l - plx_s) D/|D|^2 (mas), valid for |D| far above theta_E."""
import sys; sys.path[:0] = [".", "programs/allsky", "programs/lensing"]
import numpy as np, pandas as pd, ephem
O = "data/lensing/weigh"; K = 8.144
MM = np.array([.075, .082, .09, .102, .125, .162, .185, .23, .27, .37, .40, .44, .50, .57, .62, .70, .78, .88, .94, 1.0, 1.06, 1.18, 1.33, 1.61, 1.88])  # Pecaut and Mamajek 2013, table version 2022
MG = np.array([17.5, 16.5, 15.5, 14.26, 13.4, 12.45, 11.85, 11.21, 10.75, 10.05, 9.72, 9.29, 8.82, 8.16, 7.55, 6.83, 6.35, 5.55, 5.10, 4.64, 4.35, 3.80, 3.26, 2.51, 1.98])
def kind(G, plx, c):
    """model mass and class: WD below a line in the colour-magnitude diagram, otherwise main sequence"""
    A = G + 5 * np.log10(plx / 100); wd = (A > 10 + 2.6 * np.nan_to_num(c, nan=.5)) & (A > 9.5) & (np.nan_to_num(c, nan=9.) < 1.9); return np.where(wd, .62, np.interp(A, MG[::-1], MM[::-1])), np.where(wd, "WD", "MS"), A
def sigt(G): return np.hypot(.06, .055 * 10 ** (.2 * (np.maximum(G, 13) - 13)) * np.where(G > 17, 10 ** (.08 * (G - 17)), 1.))  # mas per transit along scan, first guess, checked against epochs in weigh_fit
def path(p, t, pE, pN, sg=1., dt=0.):
    """Lens minus source in mas, east and north, for rows p (n) at times t (m)."""
    f = lambda x: np.asarray(p[x], float)[:, None]; z = lambda x: np.nan_to_num(f(x)); c = np.cos(np.radians(f("sdec"))); dp = f("l_parallax") - z("splx"); tt = t + dt
    return ((f("l_ra") - f("sra") + 180) % 360 - 180) * c * 3.6e6 + (f("l_pmra") - z("spmra")) * tt + dp * pE, (f("l_dec") - f("sdec")) * 3.6e6 + (f("l_pmdec") - z("spmdec")) * tt + dp * pN
def cut(p): d = np.asarray(p["sg"], float) - np.asarray(p["l_phot_g_mean_mag"], float); return np.interp(d, [-2, 0, 3, 6, 9, 13], [500., 700, 1200, 1800, 2600, 4500])  # smallest separation used (mas)
def factors(p, t): P = ephem.pos(t * ephem.YR + ephem.TREF); a, d = np.radians(np.asarray(p["sra"], float)), np.radians(np.asarray(p["sdec"], float)); e = np.stack([-np.sin(a), np.cos(a), 0 * a], -1); n = np.stack([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)], -1); return -e @ P.T, -n @ P.T
def clean(d):
    """Real nearby stars only: parallax error below 0.3 mas, colour and absolute magnitude on the main sequence (or the white dwarf sequence), ruwe < 3; background source with its own five-parameter solution, clearly not a companion."""
    A = d.l_phot_g_mean_mag + 5 * np.log10(d.l_parallax / 100); ms = np.interp(d.l_bp_rp, [-.2, 0., .3, .6, .82, 1.0, 1.4, 1.84, 2.2, 2.5, 2.8, 3.2, 3.6, 4.0, 4.6, 5.0], [.5, 1.2, 2.5, 4.1, 5.3, 6.1, 7.4, 8.7, 9.6, 10.5, 11.6, 13., 14.2, 15.2, 16.4, 17.5]); wd = (A > 10 + 2.6 * d.l_bp_rp) & (d.l_bp_rp < 1.9) & (A < 16.5)
    dp = np.hypot(d.l_pmra - d.spmra, d.l_pmdec - d.spmdec); return d[d.l_bp_rp.notna() & (((A - ms).between(-3.5, 1.6)) | wd) & (d.l_parallax_error < .3) & ~(d.l_ruwe > 3) & (d.l_parallax < 780) & d.splx.notna() & (dp > .4 * np.hypot(d.l_pmra, d.l_pmdec)) & (d.splx + 3 * d.seplx < d.l_parallax)].reset_index(drop=True)
def rank():
    d = pd.read_parquet(O + "/pairs.parquet"); d = clean(d); d["M0"], d["cls"], d["MGl"] = kind(d.l_phot_g_mean_mag.values, d.l_parallax.values, d.l_bp_rp.values); T = np.linspace(-2.92, 2.55, 90); rng = np.random.default_rng(1); out = []
    for i in range(0, len(d), 20000):
        p = d[i:i + 20000]; pE, pN = factors(p, T); DE, DN = path(p, T, pE, pN); r2 = DE ** 2 + DN ** 2; k = K * (p.l_parallax.values - np.nan_to_num(p.splx.values))[:, None]; F = 0.
        for h in range(2):
            th = rng.uniform(0, 2 * np.pi, DE.shape); S, C = np.sin(th), np.cos(th); X = np.stack([S, C, S * pE + C * pN, S * T, C * T, -k * (DE * S + DN * C) / r2], -1); w = (r2 > cut(p)[:, None] ** 2) * 1.; F = F + np.einsum("nti,ntj,nt->nij", X, X, w)
        F *= (np.nan_to_num(p.nt.values, nan=40.) / (2 * len(T)) / sigt(p.sg.values) ** 2)[:, None, None]; F += np.eye(6) * np.r_[[1e-6] * 5, 1e-9]; e = np.sqrt(np.linalg.inv(F)[:, 5, 5]); out.append(pd.DataFrame(dict(eMf=e, dmin=np.sqrt(r2.min(1)), tmin=T[r2.argmin(1)], shift=p.M0.values * k[:, 0] / np.sqrt(np.where(r2 > cut(p)[:, None] ** 2, r2, np.inf).min(1))), index=p.index))
    d = d.join(pd.concat(out)); d["snr"] = d.M0 / d.eMf; d.sort_values("snr", ascending=False).to_parquet(O + "/rank.parquet"); q = d.sort_values("snr", ascending=False); q["cum"] = np.sqrt((q.snr ** 2).cumsum()); print(q[["lid", "sid", "l_phot_g_mean_mag", "sg", "l_parallax", "cls", "M0", "dmin", "tmin", "shift", "eMf", "snr", "cum"]].head(25).round(3).to_string(index=False)); print("total snr", q.cum.iloc[-1], "at 100, 300, 1000:", q.cum.iloc[[99, 299, 999]].round(1).tolist()); [print(c, "stack snr %.1f" % np.sqrt((g.snr ** 2).sum()), "pairs with snr>3:", (g.snr > 3).sum()) for c, g in q.groupby("cls")]
if __name__ == "__main__": rank()
