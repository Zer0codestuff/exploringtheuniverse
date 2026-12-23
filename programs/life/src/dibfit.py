"""Remove the ripples that the template projection makes from a real band: observed slope s = M t, M = mean over star velocities of shift^-1 (1 - Q Q^T) shift.
t = true interstellar profile. Fit t only inside the windows of the two known bands and look at what is left elsewhere."""
import sys, numpy as np, rvsio as R, linefind as L
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
z = np.load(R.D + "dib.npz"); wl = z["wl"]; Q = L.basis(40).astype(float); P = Q @ Q.T; nb = 961
def M(sig, mean=0.):
    out = np.zeros((nb, nb)); W = 0
    for k in range(-24, 25):
        g = np.exp(-.5 * ((k - mean) / sig) ** 2); W += g; I = np.eye(nb) - P
        a, b = max(0, k), min(nb, nb + k); out[a:b, a:b] += g * I[a - k:b - k, a - k:b - k]     # sun bin = star bin + k
    return out / W
win = ((wl > 860.8) & (wl < 863.8)) | ((wl > 863.8) & (wl < 866)); best = None
for sig in (2, 3, 4, 5, 7, 9):
    for me in (-2, 0, 2):
        m = M(sig, me); A = m[:, win]; lam = 1e-2; T = np.zeros(win.sum()); D2 = np.diff(np.eye(win.sum()), 2, axis=0)
        x = np.linalg.solve(A.T @ A + lam * D2.T @ D2, A.T @ z["s"]); r = z["s"] - A @ x; q = np.std(r[~win][20:-20])
        if best is None or q < best[0]: best = (q, sig, me, x, r)
print("ripple rms outside the windows: before", np.std(z["s"][~win][20:-20]), "after", best[:3], "repeatability of the halves", np.std((z["s1"] - z["s2"])[~win][20:-20]) / 2)
fig, ax = plt.subplots(2, 1, figsize=(18, 8)); ax[0].plot(wl[win], best[3]); ax[1].plot(wl, z["s"], lw=.6, color="gray"); ax[1].plot(wl, best[4], lw=1); ax[1].set_ylim(-.3, .2); plt.tight_layout(); plt.savefig(R.D + "dibfit.png", dpi=50)
