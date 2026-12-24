"""Three points in a Hubble snapshot of programme 17455: positions and fluxes per filter. usage: hst3.py <name> <E1> <N1> <E2> <N2> (mas, start offsets of points 2 and 3 from the brightest)"""
import sys; A = sys.argv[1:]; sys.path.insert(0, "programs/lensing"); sys.argv = ["x"]; import numpy as np, hstpair as h; from scipy.ndimage import spline_filter; from scipy.optimize import least_squares
Z = np.load(h.H + "psf.npz"); s = h.T(h.H + f"snap/{A[0]}.pkl", {f: spline_filter(Z[f]) for f in h.FL}, True); n = len(s.C); v0 = np.array(list(map(float, A[1:5]))) / 100
def model(X, c, i):
    o = [np.zeros(2), c["J"] @ (100 * X[2 * n:2 * n + 2]), c["J"] @ (100 * X[2 * n + 2:2 * n + 4])]; P = [s.psf(c["f"], c["x"] - X[2 * i] - a[0], c["y"] - X[2 * i + 1] - a[1]) for a in o] + [np.ones_like(c["d"])]; w = c["m"] / (c["e"] ** 2 + (.04 * np.maximum(c.get("mod", 0), 0)) ** 2); P = np.array(P); M = np.einsum("aij,bij,ij->ab", P, P, w); F = np.linalg.solve(M, np.einsum("aij,ij,ij->a", P, c["d"], w)); mod = np.einsum("a,aij->ij", F, P); return (c["d"] - mod) * np.sqrt(w), mod, F
X = np.r_[np.zeros(2 * n), v0]
for k in range(4):
    R = least_squares(lambda X: np.concatenate([model(X, c, i)[0].ravel() for i, c in enumerate(s.C)]), X, loss="soft_l1" if k == 0 else "linear", f_scale=3); X = R.x; G = [model(X, c, i) for i, c in enumerate(s.C)]
    for i, c in enumerate(s.C):
        o = [G[j][0] for j in range(n) if j != i and s.C[j]["f"] == c["f"]]; c["mod"] = G[i][1]
        if k < 3: c["m"] &= ~((G[i][0] > 4.5) & (np.max(o, 0) < .5 * G[i][0]))
print("chi2 per degree of freedom", round(sum((g[0] ** 2).sum() for g in G) / s.dof(), 2)); C = np.sqrt(np.diag(np.linalg.pinv(R.jac.T @ R.jac)))
for j in (0, 1): v = 100 * X[2 * n + 2 * j:2 * n + 2 * j + 2]; print("point", j + 2, "E N", v.round(1), "+-", (100 * C[2 * n + 2 * j:2 * n + 2 * j + 2]).round(1), "sep", np.hypot(*v).round(1), "PA", (np.degrees(np.arctan2(*v)) % 360).round(1))
for f in h.FL: q = np.array([g[2][1:3] / g[2][0] for g, c in zip(G, s.C) if c["f"] == f]); print(f, "flux over the brightest: points 2, 3 per frame", q.round(3).tolist())
