import sys; sys.path.insert(0, "programs/lensing"); import numpy as np, irfit as I; import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
s = I.Fit([I.H + f"j1600/if8a3le{k}q_flt.fits" for k in "ijkl"], 240.156555, 34.806410, 26); P = (.068, 336., .33)
def show(t, n):
    print(f"{n}: chi2 {t.chi:.0f} for {t.dof}; quasar flux {t.F[0]:.1f} e/s"); i = 2 * t.n
    if t.host: print("   host: half-light radius %.2f arcsec, flux/quasar %.3f +- %.3f" % (np.exp(t.X[i]) * .128, t.F[1] / t.F[0], t.eF[1] / t.F[0])); i += 1
    for j in range(t.ng): p = t.X[i:i + 6]; q = t.Ji @ p[:2]; print("   galaxy: E %.3f N %.3f, re %.2f arcsec, n %.1f, axis ratio %.2f, flux/quasar %.3f +- %.3f" % (*q, np.exp(p[2]) * .128, np.exp(p[3]), 1 / (1 + np.exp(-p[4])), t.F[1 + t.host + j] / t.F[0], t.eF[1 + t.host + j] / t.F[0])); i += 6
    for j in range(t.npt): q = t.Ji @ t.X[i:i + 2]; k = 1 + t.host + t.ng + j; print("   point: E %.3f N %.3f, flux/quasar %.4f +- %.4f" % (*q, t.F[k] / t.F[0], t.eF[k] / t.F[0])); i += 2
M = []
show(s.run(pair=P, host=False), "quasar only"); s.dx = s.X[:8].reshape(-1, 2)
show(s.run(pair=P, host=True, gal=[(.9, 1.)]), "quasar + host + galaxy"); M.append(s.maps())
f, a = plt.subplots(1, 2, figsize=(12, 6)); g, (d, r) = M[0]; a[0].imshow(np.arcsinh((d - np.median(d)) * 40), origin="lower", cmap="gray_r", extent=[3.2, -3.2, -3.2, 3.2]); a[1].imshow(r, origin="lower", cmap="gray_r", extent=[3.2, -3.2, -3.2, 3.2], vmin=-3, vmax=4); a[0].set_title("F160W"); a[1].set_title("residual, sigma"); plt.tight_layout(); plt.savefig(I.H + "j1600ir.png", dpi=60)
