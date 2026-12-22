"""Stream GaiaSourceWithRv (84.3 M stars) and keep: (a) stars whose straight line passes within DMAX pc of a past trajectory of 1I, 2I, 3I or of 60 random control asymptotes in the last 20 Myr, (b) straight-line approach to the Sun within 6 pc.
Output data/dynamics/iso/pool_*.parquet with the linear miss distances of the three objects."""
import sys, os, numpy as np, pandas as pd, time
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
import bulkrows as K
from concurrent.futures import ProcessPoolExecutor
D = "data/dynamics/iso/"; KM = 1.0227121650537077  # pc/Myr per km/s
AS = {"1I": (26.3915, 279.4987, 33.8649), "2I": (32.2841, 32.8027, 59.4423), "3I": (57.9680, 295.0395, -19.0709)}
def V(v, ra, de): a, d = np.radians(ra), np.radians(de); return -v * np.array([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)])
g = np.random.default_rng(4242); CT = []
for v in (26.3915, 32.2841, 57.9680):
    for _ in range(20): z = g.uniform(-1, 1); CT.append((v, g.uniform(0, 360), np.degrees(np.arcsin(z))))
VV = np.array([V(*x) for x in list(AS.values()) + CT] + [np.zeros(3)])
COL = "source_id ra dec parallax parallax_error pmra pmra_error pmdec pmdec_error parallax_pmra_corr parallax_pmdec_corr pmra_pmdec_corr tentative_parallax_bias radial_velocity radial_velocity_error rv_nb_transits rv_expected_sig_to_noise grvs_mag phot_g_mean_mag bp_rp ruwe has_systemic_rv".split()


def one(f):
    o = D + "pool_" + os.path.basename(f)
    if os.path.exists(o): return 0
    d = K._go((K.GRV, f, "parallax > 0.6 and parallax > 8 * parallax_error and radial_velocity is not null", COL))
    if d is None: return -1
    if not len(d): d.to_parquet(o); return 0
    p = d.parallax.values - np.nan_to_num(d.tentative_parallax_bias.values.astype(float), nan=-.03); a, e = np.radians(d.ra.values), np.radians(d.dec.values); u = np.c_[np.cos(e) * np.cos(a), np.cos(e) * np.sin(a), np.sin(e)]; E = np.c_[-np.sin(a), np.cos(a), 0 * a]; N = np.c_[-np.sin(e) * np.cos(a), -np.sin(e) * np.sin(a), np.cos(e)]
    x = u * (1000 / p)[:, None]; v = d.radial_velocity.values[:, None] * u + 4.74047 / p[:, None] * (d.pmra.values[:, None] * E + d.pmdec.values[:, None] * N); keep = np.zeros(len(d), bool); M = np.empty((len(d), len(VV))); T = np.empty_like(M)
    for k, w in enumerate(VV): r = (v - w) * KM; v2 = (r * r).sum(1); t = -(x * r).sum(1) / v2; T[:, k] = t; M[:, k] = np.sqrt(np.maximum(((x + r * t[:, None]) ** 2).sum(1), 0))
    s = (M[:, :-1] < 12 + 0 * M[:, :-1]) & (T[:, :-1] < 0.05) & (T[:, :-1] > -20); keep = s[:, :3].any(1) | (M[:, 3:-1] < 4) .any(1) & (T[:, 3:-1] < .05).any(1) | (M[:, -1] < 6) & (abs(T[:, -1]) < 20)
    q = d[keep].copy()
    for k, n in enumerate(AS): q["m_" + n], q["t_" + n] = M[keep, k], T[keep, k]
    q["m_sun"], q["t_sun"] = M[keep, -1], T[keep, -1]; q["ctl"] = [";".join("%d" % j for j in np.where((m < 4) & (t < .05) & (t > -20))[0]) for m, t in zip(M[keep, 3:-1], T[keep, 3:-1])]; q.to_parquet(o); return len(d)


if __name__ == "__main__":
    F = K.index(K.GRV).file.tolist(); t0 = time.time(); n = 0
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        for i, r in enumerate(ex.map(one, F)):
            n += max(r, 0)
            if r < 0: print("fail", F[i], flush=True)
            if i % 200 == 199: print(i + 1, n, "%.0fs" % (time.time() - t0), flush=True)
    print("done", n, "%.0fs" % (time.time() - t0))
