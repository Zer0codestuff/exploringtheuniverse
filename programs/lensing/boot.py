"""Parametric bootstrap of the blend question for one event. boot.py ev nsim nproc
Truth N: best no-blend lens (its own sv). Truth B: best free-blend model with theta_E = 0. Same epochs, Gaussian noise with a common term per visit.
Every data set is refitted with no blend and with a free offset blend, each with and without deflection -> data/lensing/boot_<ev>.parquet"""
import sys, os, numpy as np, pandas as pd, multiprocessing as mp
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
G = np.array([0., .1, .2, .3, .4, .6]); Z = {}
def setup(ev):
    import ofit, mlsv
    A, S = mlsv.args(ev); m = mlsv.masks(A, S); v = ofit.visits(A[0], 0.); A = (v, *A[1:]); Z.update(A=A, S=S, m=m); r = {}
    for k, mode, sg in (("N1", 1., 1), ("N0", 1., 0), ("B1", 0., 1), ("B0", 0., 0)): r[k] = mlsv.prof(A, S, mode, sg, G, m)
    Z["T"] = {"N": r["N1"], "B": r["B0"]}; return r
def model(L, mode):
    """Noise-free OGLE flux, Gaia flux, along-scan data of a fitted model."""
    import ofit
    _, sv, p, D = L; q = p["q"]; O, Gp = D["O"], D["G"]; A = np.empty(len(O[0])); ofit.amp(q, O[0], O[3], O[4], A); so = p["masks"]["so"][O[5]]; fo = np.empty(len(A))
    for s in np.unique(O[5]): c = (O[5] == s) & p["masks"]["o"]; d = O[5] == s; w = O[2][c]; X = np.c_[A[c], np.ones(c.sum())] if mode != 1. or s else A[c][:, None]; b = np.linalg.lstsq(X * w[:, None], O[1][c] * w, rcond=None)[0]; fo[d] = (np.c_[A[d], np.ones(d.sum())] if mode != 1. or s else A[d][:, None]) @ b
    B = np.empty(len(Gp[0])); ofit.amp(q, Gp[0], Gp[3], Gp[4], B); c = p["masks"]["g"]; w = Gp[2][c]; X = np.c_[B, np.ones(len(B))] if mode != 1. else B[:, None]; b = np.linalg.lstsq(X[c] * w[:, None], Gp[1][c] * w, rcond=None)[0]; fg = X @ b
    f0 = p["gs"]; K = ofit.cols(q, D["V"], f0, mode); s = p["thE"] * K[0] + p["vimE"] * K[1] + p["vimN"] * K[2]; W = D["W"]; c = np.linalg.lstsq((D["X"] * W).T, (D["y"] - s) * W, rcond=None)[0]; return fo, so / O[2], fg, p["masks"]["sg"] / Gp[2], s + c @ D["X"], sv
def sim(a):
    import ofit, mlsv
    tr, seed = a; g = np.random.default_rng(seed); fo, eo, fg, eg, y, sv = Z["M"][tr]; v, ph, og, ra, de = Z["A"]; m = Z["m"]; I0, G0 = Z["I0"]; mag = lambda f, z: z - 2.5 * np.log10(np.maximum(f, 1e-3))
    n0 = len(og[0]); Fo = fo + eo * g.normal(size=len(fo)); og2 = (og[0], mag(Fo[:n0], I0), og[2]); ph2 = (ph[0], mag(fg + eg * g.normal(size=len(fg)), G0), ph[2]); v2 = ofit.Merged(v); v2[2] = y + g.normal(size=len(y)) * np.sqrt(v[3] ** 2 + sv ** 2); q = [Z["T"][k][2]["q"] for k in "NB"]; S = Z["S"][::6] + q; A = (v2, ph2, og2, ra, de)
    try: r = {k: mlsv.prof(A, S, mode, sg, G[::2], m) for k, mode, sg in (("N1", 1., 1), ("N0", 1., 0), ("B1", 0., 1), ("B0", 0., 0))}
    except Exception as e: return None
    return dict(truth=tr, gain=r["N1"][0] - r["B1"][0], dL_n=r["N0"][0] - r["N1"][0], dL_v=r["B0"][0] - r["B1"][0], thN=r["N1"][2]["thE"], ethN=r["N1"][2]["ethE"], piN=r["N1"][2]["piE"], thB=r["B1"][2]["thE"], ethB=r["B1"][2]["ethE"], piB=r["B1"][2]["piE"], fsB=r["B1"][2]["gs"], svN=r["N1"][1])
def init(ev): r = setup(ev); fin()
def fin():
    import ofit
    Z["M"] = {"N": model(Z["T"]["N"], 1.), "B": model(Z["T"]["B"], 0.)}; Z["I0"] = (np.median(Z["A"][2][1]) if len(Z["A"][2][1]) else 18., np.median(Z["A"][1][1]))
if __name__ == "__main__":
    ev, n, p = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); r = setup(ev); o = dict(gain=r["N1"][0] - r["B1"][0], dL_n=r["N0"][0] - r["N1"][0], dL_v=r["B0"][0] - r["B1"][0], thN=r["N1"][2]["thE"], thB=r["B1"][2]["thE"]); print("observed", {k: round(x, 2) for k, x in o.items()}, "sv", r["N1"][1], r["B0"][1])
    with mp.get_context("spawn").Pool(p, init, (ev,)) as P: d = pd.DataFrame([z for z in P.imap_unordered(sim, [(t, i) for t in "NB" for i in range(n)], 4) if z])
    d.to_parquet(f"{R}/data/lensing/boot_{ev}.parquet"); print(d.groupby("truth").describe(percentiles=[.05, .5, .95, .99]).T.unstack().round(2).to_string()); N, B = d[d.truth == "N"], d[d.truth == "B"]
    print("truth no blend: P(gain >= observed) = %d/%d" % ((N.gain >= o["gain"]).sum(), len(N)), " max gain %.1f" % N.gain.max()); print("truth blend, no deflection: P(gain>=obs) %d/%d; P(no-blend theta_E >= observed) %d/%d; P(dL_n >= observed) %d/%d; P(dL_v >= observed) %d/%d" % ((B.gain >= o["gain"]).sum(), len(B), (B.thN >= o["thN"]).sum(), len(B), (B.dL_n >= o["dL_n"]).sum(), len(B), (B.dL_v >= o["dL_v"]).sum(), len(B)))
