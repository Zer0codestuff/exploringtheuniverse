"""Figure of the node gaia-dr4-quasar-pairs-hubble-check."""
import sys; N = "nodes/gaia-dr4-quasar-pairs-hubble-check/"; sys.path[:0] = [N]; import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt; import hubble_images as U, gaia_images as G; from scipy.ndimage import map_coordinates
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False}); O, B, V = "#d9622b", "#2a6fbb", "#7a4fb0"
def stack(ids, H, n=241):      # mean of the F625W frames on a sky grid centred on the brightest pixel (E left, N up), mas
    s = U.T(U.cutouts(ids), U.PS, True); e = np.linspace(H, -H, n); E, Nn = np.meshgrid(e, -e); I = []; s.fit()
    for i, c in enumerate(s.C):
        if c["f"] != "F625W": continue
        x, y = np.einsum("ij,jkl", c["J"], np.array([E, Nn])); d = c["d"]; I.append(map_coordinates(d, [y + s.X[2 * i + 1] - c["y"][0, 0], x + s.X[2 * i] - c["x"][0, 0]], order=1))
    return np.median(I, 0)
fig, ax = plt.subplots(2, 2, figsize=(12.5, 11), gridspec_kw=dict(hspace=.28, wspace=.22))
def show(a, ids, H, t, sep, pa, q):
    I = stack(ids, H); a.imshow(np.arcsinh(I / 25), origin="lower", extent=[H, -H, -H, H], cmap="gray_r"); p = np.radians(pa); v = sep * np.array([np.sin(p), np.cos(p)]); A, C = -q * v * (sep < 150), v - q * v * (sep < 150); a.set_title(t, loc="left", fontsize=12); a.set_xlabel("east (mas)"); a.set_ylabel("north (mas)"); return A, C
A, C = show(ax[0, 0], [f"if8a3l{i}q" for i in ("ec", "ed", "ee", "ef", "eg", "eh")], 260, "J1600+3448, Hubble F625W, April 2024", 68.6, 335.1, .33)
for p, s, k in ((A, "A", O), (C, "B", B)): ax[0, 0].plot(*p, "+", color=k, ms=15, mew=2); ax[0, 0].text(p[0] + (75 if s == "B" else -50), p[1] - 8, s, color=k, fontsize=15, ha="left")
ax[0, 0].text(240, -235, "crosses: the two points, 69 mas apart\n(Gaia, fitted before: 70 mas)", fontsize=10.5)
A, C = show(ax[0, 1], [f"if8a17r{i}q" for i in "ghijkm"], 420, "J0111+1713, Hubble F625W, June 2024", 216.6, 260.1, .17); a = ax[0, 1]
a.plot(*A, "o", ms=26, mfc="none", mec=O, mew=2); a.text(A[0] + 90, A[1] + 110, "A: radio core\n46 mJy (VLBA)", color=O, ha="right", fontsize=11.5); a.plot(*C, "o", ms=26, mfc="none", mec=B, mew=2); a.text(C[0] + 190, C[1] - 270, "B: no radio core\n(below 0.7 mJy;\na lens needs about 10)", color=B, ha="left", fontsize=11.5)
t = pd.read_csv(N + "data/hubble_gaia_table.csv"); t = t[t.gaia_pair_gain.notna()]; hp = (t.hubble_gain > 1500) & (t[["hubble_share_F475W", "hubble_share_F625W"]].mean(axis=1) > .03); a = ax[1, 0]; s = t[~hp]; k = s.gaia_pair_gain > 150; a.plot(s.hubble_gain.clip(1)[~k], s.gaia_pair_gain.clip(1)[~k], "o", ms=4.5, color="0.6", label=f"no pair within 0.45 arcsec in Hubble ({len(s)})"); a.plot(s.hubble_gain.clip(1)[k], s.gaia_pair_gain[k], "o", ms=6, mfc="none", mec="0.45", label="of these, rejected by the other Gaia rules"); p = t[hp]; a.plot(p.hubble_gain, p.gaia_pair_gain.clip(1), "o", ms=8, color=V, label=f"pair in Hubble ({len(p)})"); a.set_xscale("log"); a.set_yscale("log"); a.axhline(150, color="0.3", lw=1, ls="--"); a.text(1.3, 175, "first Gaia rule: gain above 150", fontsize=10)
for n, r in p.set_index("target").iterrows():
    if n[:4] in ("1600", "0111"): a.annotate("J" + n[:4], (r.hubble_gain, r.gaia_pair_gain), (-46, 2), textcoords="offset points", fontsize=11, color=V)
    if n[:4] == "0818": a.annotate("J0818\n(no clean pair)", (r.hubble_gain, r.gaia_pair_gain), (8, -8), textcoords="offset points", fontsize=10, color=V)
a.set_xlabel("Hubble: gain in chi2 of two points over one"); a.set_ylabel("Gaia: gain in chi2 of two points over one"); a.legend(frameon=False, loc="upper left", bbox_to_anchor=(-.01, 1.0), fontsize=9.5); a.set_ylim(.7, 3e5); a.set_title("All 135 targets with data from both", loc="left", fontsize=12)
q = np.radians(260.5); o, S = G.report(2784185886475192192, 218.7 * np.sin(q), 218.7 * np.cos(q), .216); l = S.lc; a = ax[1, 1]; yr = l.t + 2017.5; l["b"] = np.round(yr * 4) / 4; m0 = np.median(l.F1)
l.assign(year=yr).to_csv(N + "data/j0111_light_curves.csv", index=False)
for k, c, nm in (("F1", O, "A"), ("F2", B, "B")): r = l[k] / m0; a.plot(yr, r, "o", ms=3.5, color=c, alpha=.35, mec="none"); g = pd.DataFrame(dict(b=l.b, r=r, y=yr)).groupby("b").agg(r=("r", "median"), y=("y", "mean")); a.plot(g.y, g.r, "-", color=c, lw=2, label=nm)
a.set_ylim(0, None); a.set_xlabel("year"); a.set_ylabel("flux (median of A = 1)"); a.legend(frameon=False); a.set_title("J0111+1713 in Gaia's images: A fades, B does not", loc="left", fontsize=12)
fig.savefig(N + "figure1.png", dpi=130, bbox_inches="tight")
