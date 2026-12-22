"""Can ordinary stars be the lens? SED fit source + lens: sed_fit.py source_id G_unmagnified [posterior.parquet ...]
Source: Castelli and Kurucz model, free Teff, logg, [M/H], size and E(B-V) (0 to 0.45). Lens: 0, 1, 2 or 3 main-sequence stars of equal mass with total mass M at distance D (size and Teff: Mamajek table, solar; same extinction, and none as a check). No free parameter in the lens light.
Then the SED likelihood is averaged over the lens-model posterior (M, D). Errors: catalogue + 0.03 mag (u, v 0.06). Photometry outside the event only."""
import sys, json, numpy as np, pandas as pd; from scipy.interpolate import RegularGridInterpolator as RGI; from scipy.optimize import least_squares
A = np.load("data/sed/grid.npz"); BN = [str(b) for b in A["bands"]]; ZP = {"2MASS.J": 1594., "2MASS.H": 1024., "2MASS.Ks": 666.8, "WISE.W1": 309.54, "WISE.W2": 171.787, "GAIA3.G": 3228.75, "GAIA3.Gbp": 3552.01, "GAIA3.Grp": 2554.95}; PC, RS = 3.0857e18, 6.957e10
def table():
    L = [l.split() for l in open("data/sed/mamajek.txt")]; i = next(k for k, l in enumerate(L) if l and l[0] == "#SpT"); h = L[i]; R = []
    for l in L[i + 1:]:
        if l and l[0] == "#SpT": break
        if len(l) >= len(h) - 1:
            try: R.append([float(l[h.index(c)]) for c in ("Teff", "R_Rsun", "Msun", "M_G")])
            except ValueError: pass
    d = pd.DataFrame(R, columns=["T", "R", "M", "MG"]); return d[(d.M < 6) & (d["T"] > 2400)].drop_duplicates("M").sort_values("M")
MS = table()
def phot(s):
    d = json.load(open(f"data/sed/{s}.json")); P = {}; ok = lambda v: isinstance(v, (int, float)) and np.isfinite(v) and v > 0; f = d["tmass"][0] if d["tmass"] else {}
    for b, m, e in (("2MASS.J", "j_m", "j_cmsig"), ("2MASS.H", "h_m", "h_cmsig"), ("2MASS.Ks", "k_m", "k_cmsig")):
        if ok(f.get(m)) and ok(f.get(e)): P[b] = f[m], f[e]
    f = d["allwise"][0] if d["allwise"] else {}
    for b, m, e in (("WISE.W1", "w1mpro", "w1sigmpro"), ("WISE.W2", "w2mpro", "w2sigmpro")):
        if ok(f.get(m)) and ok(f.get(e)): P[b] = f[m], f[e]
    if isinstance(d["ps1"], list) and d["ps1"]:
        r = d["ps1"][0]
        for j, b in enumerate("grizy"):
            if ok(r[4 + 2 * j]) and r[4 + 2 * j] > dict(g=14.5, r=15, i=15, z=14, y=13)[b] - .3: P["PS1." + b] = r[4 + 2 * j], .01
    f = d["skymapper"][0] if isinstance(d["skymapper"], list) and d["skymapper"] else {}; has = "PS1.r" in P
    for b in "uvgriz":
        if (b in "uv" or not has) and ok(f.get(b + "_psf")) and f[b + "_psf"] > 10: P["SkyMapper." + b] = f[b + "_psf"], f["e_" + b + "_psf"]
    g = d["gaia"]
    if not has: P["GAIA3.Gbp"], P["GAIA3.Grp"] = (g["phot_bp_mean_mag"], .01), (g["phot_rp_mean_mag"], .01)
    return P
def flux(P):
    b = list(P); m = np.array([P[k][0] for k in b]); e = np.array([np.hypot(P[k][1], .06 if k in ("SkyMapper.u", "SkyMapper.v") else .03) for k in b]); piv = np.array([A["pivot"][BN.index(k)] for k in b]); f = np.array([ZP.get(k, 3631.) for k in b]) * 1e-23 * 2.99792458e18 / piv ** 2 * 10 ** (-.4 * m); return b, f, f * e * .921
class Grid:
    def __init__(s, bands):
        j = [BN.index(b) for b in bands]; G = np.log(A["G"][..., j]); T = np.log10(A["TE"].astype(float)); k = 3                                                                          # logg from 3 on; hotter stars lack low gravity
        for c in range(G.shape[2] - 2, -1, -1): G[:, :, c] = np.where(np.isfinite(G[:, :, c]), G[:, :, c], G[:, :, c + 1])
        for b in range(1, G.shape[1]): G[:, b] = np.where(np.isfinite(G[:, b]), G[:, b], G[:, b - 1])
        s.f = RGI((A["Z"], T, A["LG"], A["EB"]), G, bounds_error=False, fill_value=None); s.lo = np.array([-2., np.log10(4000), 2., 0.]); s.hi = np.array([0., np.log10(19000), 5., .45])
    def __call__(s, z, t, g, e): return np.exp(s.f((z, t, g, e)))
def star(G, M, D, eb, z=0.):
    """Flux at Earth of one main-sequence star of mass M (Msun) at D pc."""
    T = np.interp(M, MS.M, MS["T"]); R = np.interp(M, MS.M, MS.R); s = (T / 3500) ** 4 if T < 3500 else 1.; return G(z, np.log10(max(T, 3500.)), 4.5, eb) * s * (R * RS / (D * PC)) ** 2
def fit(G, f, e, lens=None, starts=None):
    """lens = (n, total mass, distance, extinction factor); returns chi2, parameters, model parts."""
    def parts(x): L = lens[0] * star(G, lens[1] / lens[0], lens[2], x[3] * lens[3]) if lens else 0 * f; m = G(*x[:4]); a = max(np.sum(m * (f - L) / e ** 2) / np.sum(m * m / e ** 2), 0.); return a * m, L
    def fun(x): a, L = parts(x); return (f - a - L) / e
    b = min((least_squares(fun, np.clip(x0, G.lo + 1e-4, G.hi - 1e-4), bounds=(G.lo, G.hi), x_scale=[.5, .03, .5, .05], diff_step=1e-3) for x0 in (starts if starts is not None else [[z, np.log10(t), g, .15] for z in (-1.5, -.3) for t in (5000, 6500, 8000, 9500, 12000) for g in (3., 4.3)])), key=lambda r: r.cost); return 2 * b.cost, b.x, parts(b.x)
def main(s, files, P=None):
    P = P or phot(s); b, f, e = flux(P); G = Grid(b); c0, x0, p0 = fit(G, f, e); print(s, "bands", len(b)); print("  source alone: chi2 %.1f for %d bands - 5; Teff %.0f logg %.1f [M/H] %.1f E(B-V) %.2f" % (c0, len(b), 10 ** x0[1], x0[2], x0[0], x0[3])); print("  residuals mag:", " ".join("%s %+.3f" % (k, -2.5 * np.log10(v / m)) for k, v, m in zip(b, f, p0[0])))
    F = [np.quantile(np.exp(0), .5)]; lm = np.linspace(.3, 6, 24); md = np.geomspace(300, 8000, 16); gr = {}; st = [[z, np.log10(t), g, .15] for z in (-1.5, -.3) for t in (5500, 8000, 11000) for g in (3.5,)] + [list(x0)]
    M = np.array([.5, .7, .85, 1., 1.2, 1.5, 1.8, 2.2, 2.8, 3.6, 4.5, 6.])
    for n in (1, 2, 3):
        for ex in (1., 0.): gr[n, ex] = np.array([[fit(G, f, e, (n, m, D, ex), st)[0] for D in md] for m in M])
    print("  chi2 increase with lens light, extinction as source / none (whichever is smaller). Lens at 1000, 1500, 2500 pc:")
    for n in (1, 2, 3): print("   %d stars " % n + "; ".join("M %.1f: %s" % (m, " ".join("%.0f" % np.interp(np.log(D), np.log(md), np.minimum(gr[n, 1.], gr[n, 0.])[i] - c0) for D in (1000, 1500, 2500))) for i, m in enumerate(M) if m in (.7, 1., 1.5, 2.2, 2.8)))
    g = json.load(open(f"data/sed/{s}.json"))["gaia"]; rg = np.random.default_rng(1); R = {}
    for q in files:
        d = pd.read_parquet(q).sample(6000, random_state=1, replace=True); D = np.clip(1000 / (d.pi_rel + np.clip(rg.normal(g["parallax"], g["parallax_error"], len(d)), .02, None)), md[0], md[-1]).values; m = d.M.values; w = d.piE.values if q.endswith("_sc.parquet") else np.ones(len(d)); print("  posterior %s" % q.split("/")[-1])
        for n in (1, 2, 3):
            c = np.minimum(gr[n, 1.], gr[n, 0.]) - c0; v = RGI((np.log(M), np.log(md)), c, bounds_error=False, fill_value=None)((np.log(np.clip(m, M[0], M[-1])), np.log(D))); L = np.exp(-.5 * np.clip(v, 0, None)); print("   %d normal stars: chi2 increase median %.0f, smallest 1%% %.1f; evidence against a dark lens %.1e; share of posterior with increase < 9: %.4f; for M > 1.4: median %.0f, smallest 1%% %.1f" % (n, np.median(v), np.quantile(v, .01), L.mean(), (v < 9).mean(), np.median(v[m > 1.4]), np.quantile(v[m > 1.4], .01)))
    np.savez(f"data/sed/{s}_grid.npz", M=M, D=md, c0=c0, **{f"n{n}_{int(ex)}": gr[n, ex] for n, ex in gr}); return c0, gr
if __name__ == "__main__":
    s = int(sys.argv[1]); P = phot(s); X = json.load(open(f"data/sed/{s}_base.json")) if __import__("os").path.exists(f"data/sed/{s}_base.json") else {}; P.update({k: tuple(v) for k, v in X.items()}); print({k: (round(a, 3), round(b, 3)) for k, (a, b) in P.items()}); main(s, sys.argv[2:], P)
