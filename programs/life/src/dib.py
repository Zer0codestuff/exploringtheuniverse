"""Search 2b: absorption that follows interstellar matter. Residual stacks per HEALPix level 4 cell in the frame of the Sun, regressed on the depth of the 862.3 nm band.
Two halves of the sky (even and odd cells) give the repeatability."""
import glob, numpy as np, rvsio as R
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
B = np.zeros((3072, 2, 2, 961)); n = 0
for f in glob.glob(R.D + "out/stack/*.npz"):
    if ".tmp" in f: continue
    z = np.load(f); B[z["cell"]] += z["B"]; n += len(z["files"])
b = B[:, 0]; w = b[:, 1]; y = np.where(w > 0, b[:, 0] / np.maximum(w, 1e-9), 0); wl = R.WL
core = (wl > 862.15) & (wl < 862.5); side = ((wl > 861.2) & (wl < 861.7)) | ((wl > 863.0) & (wl < 863.5))
def wm(m): return (y[:, m] * w[:, m]).sum(1) / np.maximum(w[:, m].sum(1), 1e-9)
D = -(wm(core) - wm(side)); ok = w[:, 480] > 1e5; print(n, "files; cells", ok.sum(), "band depth percentiles", np.percentile(D[ok], [5, 25, 50, 75, 95]))
def reg(k):
    W = w[k]; x = D[k][:, None]; mx = (W * x).sum(0) / W.sum(0); my = (W * y[k]).sum(0) / W.sum(0); s = (W * (x - mx) * (y[k] - my)).sum(0) / (W * (x - mx) ** 2).sum(0)
    r = y[k] - my - s * (x - mx); e = np.sqrt((W * r ** 2).sum(0) / W.sum(0) / (W * (x - mx) ** 2).sum(0) * W.sum(0) / max(k.sum() - 2, 1)); return s, e
i = np.arange(3072); s, e = reg(ok); s1, e1 = reg(ok & (i % 2 == 0)); s2, e2 = reg(ok & (i % 2 == 1))
np.savez(R.D + "dib.npz", s=s, e=e, s1=s1, s2=s2, wl=wl)
fig, ax = plt.subplots(3, 1, figsize=(18, 11)); ax[0].plot(wl, s); ax[1].plot(wl, s); ax[1].fill_between(wl, -3 * e, 3 * e, alpha=.3, color="orange"); ax[1].set_ylim(-.3, .15)
ax[2].plot(wl, s1, lw=.8); ax[2].plot(wl, s2, lw=.8); ax[2].set_ylim(-.3, .15); plt.tight_layout(); plt.savefig(R.D + "dib.png", dpi=50)
