"""Figure of the J1528+3637 node."""
import sys; sys.path[:0] = ["nodes/gaia-dr4-hidden-quad-lens-j1528"]; import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, warnings; warnings.simplefilter("ignore")
import ground_images as C, spectrum as D
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False}); RA, DE = 232.194744, 36.630981; pair = (-.0398, -.0704, .48); N = "nodes/gaia-dr4-hidden-quad-lens-j1528/"
B, O, V, K = "#2a6fbb", "#d9622b", "#7a4fb0", "#333333"
fig = plt.figure(figsize=(15, 10.4)); gs = fig.add_gridspec(2, 6, height_ratios=[1, 1], hspace=.3, wspace=.9)
fr = C.setup(RA, DE, [C.cadc("2159332p", RA, DE), C.cadc("2159191p", RA, DE)]); f1 = C.fit(fr, 0, pair, list(np.concatenate([f.dast for f in fr])), False); f = C.fit(fr, 2, pair, [*f1["x"], -.95, .4, np.log(.8), .8, 100, 4, -1.45, -.45, -1.05, 1.25]); X = f["x"][4:]; F = fr[0]; o = f["out"][0]; c, M = o["c"], o["M"]; q = (M[:, 0] * c[0]).reshape(F.D.shape); g = (M[:, 1] * c[1]).reshape(F.D.shape)
from scipy.ndimage import map_coordinates
def sky(im, H=2.7, n=300): e = np.linspace(H, -H, n); E, Nn = np.meshgrid(e, -e); x, y = np.einsum("ij,jkl", F.J, np.array([E + f["x"][0], Nn + f["x"][1]])); return map_coordinates(im, [y + F.fy + C.R, x + F.fx + C.R], order=3)
for j, (im, t) in enumerate(((F.D, "CFHT, July 2017"), (F.D - q - g, "same, quasar pair and galaxy removed"))):
    a = fig.add_subplot(gs[0, 2 * j:2 * j + 2]); I = sky(im); a.imshow(np.arcsinh(I / (3 * F.sd)) if j == 0 else I, origin="lower", extent=[2.7, -2.7, -2.7, 2.7], cmap="gray_r", vmin=None if j == 0 else -2 * F.sd, vmax=None if j == 0 else 11 * F.sd); a.set_title(t, loc="left", fontsize=12); a.set_xlabel("arcsec east"); a.set_ylabel("arcsec north" if j == 0 else "")
    for x, y, s, dx, dy, cc in ((0, 0, "A + B", .75, -.55, O), (X[0], X[1], "galaxy", .45, .75, V), (X[6], X[7], "image 3", -.15, -.55, B), (X[8], X[9], "image 4", -.25, .45, B)):
        if j or s in ("A + B", "galaxy"): a.annotate(s, (x, y), (x + dx, y + dy), color=cc, ha="center", fontsize=11, arrowprops=dict(arrowstyle="-", color=cc, lw=1)); 
        if j and s.startswith("image"): a.add_patch(plt.Circle((x, y), .3, fill=False, color=cc, lw=1.4))
a = fig.add_subplot(gs[0, 4:6]); t = np.radians(209.5); d = 80.9; A = np.array([-.48 * d * np.sin(t), -.48 * d * np.cos(t)]); Bp = np.array([.52 * d * np.sin(t), .52 * d * np.cos(t)]); a.set_title("Gaia: A and B, 81 mas apart", loc="left", fontsize=12)
for p, s, cc in ((A, "A", O), (Bp, "B", "#8c3a12")): a.plot(*p, "o", ms=16, color=cc); a.text(p[0] - 11, p[1], s, va="center", fontsize=13, color=cc)
a.annotate("", 62 * np.array([X[0], X[1]]) / np.hypot(X[0], X[1]), (0, 0), arrowprops=dict(arrowstyle="->", color=V, lw=1.6)); a.text(-66, 16, "to the galaxy\n0.9 arcsec", color=V, ha="right" if 0 else "center", va="top", fontsize=10); a.set_xlim(100, -100); a.set_ylim(-100, 100); a.set_aspect("equal"); a.set_xlabel("mas east"); a.set_ylabel("mas north")
a = fig.add_subplot(gs[1, :3]); l = pd.read_csv(N + "data/pair_light_curve.csv"); yr = l.t + 2017.5; T0 = np.median(l.F1 + l.F2)
l["b"] = np.round(yr * 5) / 5; 
for k, cc, nm, m in (("F1", O, "A (Gaia)", "o"), ("F2", "#8c3a12", "B (Gaia)", "s")):
    r = -2.5 * np.log10(l[k] / np.median(l[k])); a.plot(yr, r, m, color=cc, ms=3.5, alpha=.35, mec="none"); z = pd.DataFrame(dict(b=l.b, r=r, y=yr)).groupby("b").agg(r=("r", "median"), y=("y", "mean"), n=("r", "size")); a.plot(z.y, z.r, "-", color=cc, lw=1.8, label=nm)
t1, t2 = 2016.22, 2017.56; base = -2.5 * np.log10(np.median((l.F1 + l.F2)[(yr > 2015.9) & (yr < 2016.5)]) / T0)
for v, e, cc, nm, m, dx in ((.725, .05, B, "image 3 (r)", "D", -.05), (.637, .09, "#58a5d8", "image 4 (r)", "^", .05), (.055, .05, V, "galaxy (r)", "P", 0)): a.errorbar([t1 + dx, t2 + dx], [base, base + v], [.0, e], fmt=m + "--", color=cc, ms=8, lw=1.3, label=nm)
a.invert_yaxis(); a.set_ylabel("magnitude change"); a.set_xlabel("year"); a.set_title("Images 3 and 4 fade with A and B, the galaxy does not", loc="left", fontsize=12); a.legend(frameon=False, ncol=3, fontsize=10, loc="lower left"); a.set_ylim(1.35, -.65)
a = fig.add_subplot(gs[1, 3:]); s, _ = D.spectrum("main", "dark", 9771, 39633015885793921); tpl = D.load(); D.SMOOTH = 0; lq, Q, lg, Ar = tpl; w, y, iv = D.rebin(s, 9); r = w / 3.413; k = (r > 1240) & (iv > 0); w, y, iv, r = w[k], y[k], iv[k], r[k]; x = (w - w.mean()) / np.ptp(w); Mq = np.array([np.interp(r, lq, v) * p for v in Q for p in (1, x)]).T; b = None
for u in Ar:
    P = np.c_[Mq, np.interp(w / 1.4839, lg, u)]; cf = np.linalg.lstsq(P * iv[:, None] ** .5, y * iv ** .5, rcond=1e-10)[0]; h = (((y - P @ cf) ** 2) * iv).sum()
    if cf[-1] > 0 and (b is None or h < b[0]): b = (h, P, cf)
qs = b[1][:, :-1] @ b[2][:-1]; gg = b[1][:, -1] * b[2][-1]; a.step(w, y - qs, lw=.7, color="0.55", label="DESI spectrum, quasar removed"); a.plot(w, gg, color=V, lw=1.5, label="old galaxy at z = 0.484"); a.set_ylim(-.4, 3.1); a.set_xlim(4600, 9800)
for n, v, yy in (("Ca K, H", 3951, 2.05), ("G", 4305.6, 2.05), (r"H$\beta$", 4862.7, 2.35), ("Mg", 5176.6, 2.35), ("Na", 5895.6, 2.5)): a.annotate(n, (v * 1.484, yy - .25), (v * 1.484, yy), ha="center", fontsize=10, arrowprops=dict(arrowstyle="-", lw=.8))
a.set_xlabel("wavelength (Å)"); a.set_ylabel(r"flux ($10^{-17}$ erg s$^{-1}$ cm$^{-2}$ Å$^{-1}$)"); a.set_title("Redshift of the lens galaxy", loc="left", fontsize=12); a.legend(frameon=False, fontsize=10, loc="upper left")
fig.savefig(N + "figure1.png", dpi=110, bbox_inches="tight")
