"""Goal F: efficiency and forecast from the injections. dwdfc.py tag [tag ...]  (e.g. 0_16 16_17)"""
import sys, numpy as np, pandas as pd; D = "data/dynamics/dwd/"; B = np.array([.1, .2, .35, .6, .8, 1.25, 2., 2.8, 4.])
sma = lambda P, M=1.24: (M * P**2)**(1 / 3)
def accept(r): return (r.z > 14) & (r.e < .8) | (r.z > 22) & (r.e < .92)
def wdq(q, k):
    """prior of the light-centre factor: 0 flat 0 to 0.5; 1 drawn from two white dwarfs of 0.62 +- 0.12 with a magnitude difference |N(0, 1.5)|"""
    if k == 0: return (q < .5) * 1.
    g = np.random.default_rng(1); m = np.clip(g.normal(.62, .12, (2, 200000)), .2, 1.2); l = 10**(-.4 * np.abs(g.normal(0, 1.5, 200000))); f = np.abs(m[1] / m.sum(0) - l / (1 + l)); h, e = np.histogram(f, np.linspace(0, .6, 31), density=True); return h[np.clip(np.digitize(q, e) - 1, 0, 29)]
def load(kind, tags): r = pd.concat([pd.read_parquet(D + f"{kind}_{t}.parquet") for t in tags]); return r[r.z.notna()].copy()
def matrix(i, kq, ke):
    """E[j, k]: chance that an orbit with true a in bin j is accepted with measured a in bin k"""
    w = wdq(i.dq, kq) * {0: i.ei < .9, 1: i.ei < .5}[ke]; ok = accept(i); am = sma(i.P); jt = np.digitize(i.ai, B) - 1; jm = np.digitize(am, B) - 1; n = len(B) - 1; T = np.array([w[jt == j].sum() for j in range(n)]); return np.array([[w[(jt == j) & ok & (jm == k)].sum() for k in range(n)] for j in range(n)]) / T[:, None]
if __name__ == "__main__":
    np.set_printoptions(linewidth=170, precision=2, suppress=True)
    for t in sys.argv[1:]:
        i = load("inj", [t]); q = pd.read_parquet(D + f"SEALED_data_{t}.parquet"); N = q.z.notna().sum(); print("\n", t, "usable stars", N, "injections", len(i)); ok = accept(i)
        for kq in (0, 1):
            for ke in (0, 1): E = matrix(i, kq, ke); print(f"light-centre prior {kq}, eccentricity prior {ke}: accepted", E.sum(1), "right bin", np.diag(E)); L = np.log10(B[1:] / B[:-1]); print("   expected per bin for 2.8% per factor 10:", N * .028 * (L @ E), "total %.0f" % (N * .028 * (L @ E)).sum())
        print("   accepted by factor (steps 0.05):", np.array([ok[(i.dq >= x) & (i.dq < x + .05) & i.ai.between(.2, 2)].mean() for x in np.arange(0, .6, .05)]), "ratio of a: ", np.round((sma(i.P) / i.ai)[ok & i.ai.between(.1, 2.8)].quantile([.05, .16, .5, .84, .95]).values, 2))
