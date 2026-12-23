"""Round 8 forecast: visible stars thrown out of every globular cluster in the last T Myr. No sky data of escapers are used.
Rates: Hills mechanism, Pfahl 2005 as in Fragione & Gualandris 2019 eqs 11, 12 (binary share 0.1, a 0.1 AU): 'real' = smaller of full and empty loss cone, 'max' = larger. Encounters: Evans+ 2025 total (6300 in 500 Myr) shared by rho_c^2 rc^3 / sigma. Evaporation: M/(2 Tdiss).
Visible: G < Glim after the flight. Luminosity function: counts of members per solar mass in near clusters. Every star equally likely to be thrown out (generous for giants)."""
import sys, numpy as np, pandas as pd; sys.path.insert(0, "programs/clusters/src"); import ejorb as O
g = pd.read_parquet("data/clusters/gcorb.parquet"); g = g[g.rt.notna() & g.pmra.notna() & (g.D < 60)].reset_index(drop=True); rng = np.random.default_rng(1)
# luminosity function per Msun (upper envelope of 5 near clusters: crowding only removes stars)
E = np.arange(-4, 6.01, .5); L = []
for n in ("NGC_6397", "NGC_3201", "NGC_6121", "NGC_288", "NGC_6809", "NGC_362"):
    q = g[g.name == n].iloc[0]; m = pd.read_parquet(f"data/clusters/members/{n}.parquet"); m = m[(np.hypot(m.pmra - q.pmra, m.pmdec - q.pmdec) < 3 * np.hypot(.4, np.hypot(m.pmra_error, m.pmdec_error)))]; MG = m.phot_g_mean_mag - 5 * np.log10(q.D * 100) - {"NGC_6397": .5, "NGC_3201": .65, "NGC_6121": 1.0, "NGC_288": .08, "NGC_6809": .22, "NGC_362": .13}[n]; h = np.array([(MG < x).sum() for x in E]) / q.M; L.append(h); print(n, len(m), "per 1e5 Msun brighter than M_G 0, 2, 3, 4:", (np.interp([0, 2, 3, 4], E, h) * 1e5).round())
LF = np.median(L, 0); print("median", (np.interp([0, 2, 3, 4], E, LF) * 1e5).round())
n5, sg = 10**g.lrhoc / .8 / 1e5, g.sig0 / 10; enc = (10**g.lrhoc)**2 * g.rc**3 / g.sig0; g["enc"] = 12.6 * enc / enc.sum(); g["eva"] = g.M / .4 / (2 * g.Tdiss * 1e3)
for M in (1e3, 3e3, 1e4): f, e = .1 * n5 * (M / 1e3)**(4 / 3) / sg, .1 * n5**2 * (M / 1e3)**3 * sg**-9.; g[f"h{int(M/1e3)}r"], g[f"h{int(M/1e3)}m"] = np.minimum(f, e), np.maximum(f, e)
def visible(T, vlo, vhi, Gl, N=600):
    """share per ejected star (per Msun LF x 0.4 Msun per star) visible, for each cluster"""
    c0 = O.cart(g.ra.values, g.dec.values, g.D.values, g.pmra.values, g.pmdec.values, g.rv.values, "huang"); dt = .25; x, v, X = c0[:3].copy(), c0[3:].copy(), []; A = O.acc(x, "gala")
    nt = int(T / dt); path = [np.concatenate([x, v])]
    for i in range(nt): v = v - A * dt / 2; x = x - v * O.K * dt; A = O.acc(x, "gala"); v = v - A * dt / 2; path.append(np.concatenate([x, v]))
    P = np.array(path); k = rng.integers(0, nt, (len(g), N)); s = P[k, :, np.arange(len(g))[:, None]].reshape(-1, 6).T; u = rng.standard_normal((3, s.shape[1])); u /= np.sqrt((u**2).sum(0)); sp = np.exp(rng.uniform(np.log(vlo), np.log(vhi), s.shape[1])); x, v = s[:3], s[3:] + u * sp; age = k.ravel(); A = O.acc(x, "gala")
    for i in range(nt):
        m = age > i
        if not m.any(): break
        v[:, m] += A[:, m] * dt / 2; x[:, m] += v[:, m] * O.K * dt; A[:, m] = O.acc(x[:, m], "gala"); v[:, m] += A[:, m] * dt / 2
    d = np.sqrt((x[0] + 8.178)**2 + x[1]**2 + x[2]**2); al = .1 + .5 * np.exp(-abs(x[2]) / .15) * np.minimum(d, 8) ; return (np.interp(Gl - 5 * np.log10(d * 100) - al, E, LF, left=0) * .4).reshape(len(g), N).mean(1)
R = []
for Gl in (14.5, 15.5):
    for T in (50, 200):
        vh, ve, vv = visible(T, 100, 600, Gl), visible(T, 20, 200, Gl), visible(T, 4, 10, Gl); print(f"G < {Gl}, last {T} Myr. visible share of ejected stars (median, best): hills {np.median(vh):.1e} {vh.max():.1e}")
        for c, w in (("eva", vv), ("enc", ve), ("h1r", vh), ("h3r", vh), ("h10r", vh), ("h1m", vh), ("h3m", vh), ("h10m", vh)):
            y = g[c] * T * w; o = np.argsort(-y.values)[:4]; print("   %-5s ejected per cluster and Myr median %.2g max %.2g | VISIBLE all clusters %.2f | best:" % (c, g[c].median(), g[c].max(), y.sum()), ", ".join("%s %.2f" % (g.name[i], y[i]) for i in o))
            if Gl == 15.5 and T == 200: g["vis_" + c] = y
g.to_parquet("data/clusters/r8/escfore.parquet")
