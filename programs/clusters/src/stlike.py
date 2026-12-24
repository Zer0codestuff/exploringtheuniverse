"""Round 10: which model stream looks like C-19 in three directions? Likelihood of the 32 stars under the residual cloud of each model stream. stlike.py [nmock]"""
import sys, glob, os, numpy as np; A = sys.argv[1:]; sys.argv = ["x"]; sys.path.insert(0, "programs/clusters/src"); import stfit as F, ststream as S; from scipy.optimize import minimize
n = "C-19"; a, b, w = -10, 38, 5; Rm = S.rot(n); WH = A[1] if len(A) > 1 else ""; PB = float(A[2]) if len(A) > 2 else .05
if WH:                                                                      # new | both: with the Yuan+ 2025 stars (stjoint.py)
    sys.argv = ["x", "none"]; import stjoint as J; tb = J.both(WH); jj = dict(zip(tb.id, tb.src)); S.table = lambda n: tb; D = F.data(n, floor=0.); D["eV"] = np.where([jj[i] == 0 for i in D["id"]], np.hypot(D["eV"], .92), D["eV"])
else: D = F.data(n)
N = len(D["x"]); xs = D["x"] * F.HW[n] + F.ME[n]["phi1"]
def cloud(f):
    f1, f2, d, m1, m2, v = np.load(f)["o"].astype(float); i = (f1 > a) & (f1 < b) & (np.abs(f2) < 12) & (d < 40)
    if i.sum() < 60: return None
    x = (f1 - 14.) / 15; k = i.copy(); q = lambda y, k, o=2: np.polyval(np.polyfit(x[k], y[k], o), x)
    for _ in range(8): r = f2 - q(f2, k); k = i & (np.abs(r) < w)
    dt = q(d, k, 1); sx = S.sun(f1, f2, Rm); al, ac = S.K * dt * m1 + sx[0], S.K * dt * m2 + sx[1]; g = k & (np.abs(v - np.median(v[k])) < 80)
    for _ in range(6): Y = [y - q(y, g) for y in (v, al, ac)]; g = k & (np.abs(Y[0]) < 45) & (np.abs(Y[1]) < 90) & (np.abs(Y[2]) < 45)
    return (f1[g], np.stack(Y, 1)[g]) if g.sum() >= 40 else None
C = {}
for f in sorted(g_ for g_ in glob.glob(S.O + "sim/C-19_*.npz") if (("old" in g_ or "dwarf6" in g_) == (len(A) > 3))):
    c = cloud(f)
    if c: C[os.path.basename(f)[5:-4]] = c
cl = lambda k: k.rsplit("_", 1)[0]; E = np.zeros((N, 3, 3)); E[:, 0, 0] = D["eV"]**2 + .25; E[:, 1, 1] = D["ea"]**2 + .25; E[:, 2, 2] = D["eb"]**2 + .25; E[:, 1, 2] = E[:, 2, 1] = D["cab"]; E2 = E.copy(); E2[:, 0, 0] += 144
I1, I2 = np.linalg.inv(E), np.linalg.inv(E2); n1, n2 = ((2 * np.pi)**-1.5 / np.sqrt(np.linalg.det(q)) for q in (E, E2)); P = np.stack([D["x"] * 0 + 1, D["x"], D["x"]**2], 1)
def lnL(t, Y, Z):
    r = (Y - P @ t.reshape(3, 3))[:, None] - Z[None]; e = lambda I: np.exp(-.5 * ((r @ I) * r).sum(2)).mean(1); return np.log(.97 * ((1 - PB) * n1 * e(I1) + PB * n2 * e(I2)) + .03 / 120**3).sum()
def best(Y, Z):
    Z = Z if len(Z) <= 300 else Z[np.random.default_rng(0).choice(len(Z), 300, replace=False)]; t = np.linalg.lstsq(P, Y, rcond=None)[0].ravel(); return max(-minimize(lambda q: -lnL(q, Y, Z), t * s, method="L-BFGS-B", options=dict(maxiter=40)).fun for s in (1.,))
def classes(Y, skip=None):
    r = {}
    for k, (f, Z) in C.items():
        if k != skip: r.setdefault(cl(k), []).append(best(Y, Z))
    return {c: np.logaddexp.reduce(v) - np.log(len(v)) for c, v in r.items()}
def ratio(r): return max(v for c, v in r.items() if c[:5] != "dwarf") - max(v for c, v in r.items() if c[:5] == "dwarf")
def mock(k, rng):
    f, Z = C[k]; j = [rng.choice(np.argsort(np.abs(f - x))[:max(8, len(f) // 12)]) for x in xs]; e = np.stack([rng.multivariate_normal(np.zeros(3), M) for M in E]); e[:, 0] += 12 * rng.normal(size=N) * (rng.random(N) < PB); return Z[j] + e
if __name__ == "__main__":
    print({k: len(v[0]) for k, v in C.items()}); r = classes(np.stack([D["V"], D["al"], D["ac"]], 1)); m = max(r.values()); print("C-19, ln likelihood below the best:", {c: round(v - m, 1) for c, v in r.items()}); r0 = ratio(r); print("ln(small parent / dwarf) = %.1f" % r0, flush=True); rng = np.random.default_rng(5); O = {}; nm = int(A[0]) if A else 20
    for k in C:
        O.setdefault(cl(k), []).extend(ratio(classes(mock(k, rng), k)) for _ in range(nm)); print(k, np.round(np.percentile(O[cl(k)][-nm:], [5, 50, 95]), 1), "as high %.2f" % np.mean(np.array(O[cl(k)][-nm:]) >= r0), flush=True)
    for c, v in O.items(): print(c, len(v), np.round(np.percentile(v, [1, 5, 50, 95, 99]), 1), "as high %.4f as low %.4f" % (np.mean(np.array(v) >= r0), np.mean(np.array(v) <= r0)))
    np.savez(S.O + "stlike%s.npz" % WH, r0=r0, **O)
