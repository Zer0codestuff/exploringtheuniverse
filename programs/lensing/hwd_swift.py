"""Audit (b, d): own apertures on the raw Swift sky images of 312030271703261440. Counts / exposure in 3 arcsec, aperture correction and cross-talk from isolated stars in the same image; positions by centroid against Gaia stars of the field."""
import sys, io, gzip, requests, numpy as np, pandas as pd; sys.path.insert(0, "."); from astropy.io import fits; from astropy.wcs import WCS; from gdr4.tap import tap; from scipy.ndimage import maximum_filter
g = tap("select source_id, ra, dec, pmra, pmdec, phot_g_mean_mag as g, phot_bp_mean_mag as bp, phot_rp_mean_mag as rp from gaiadr4.gaia_source where 1=contains(point(ra,dec),circle(13.4503,29.70485,0.13)) and phot_g_mean_mag<19.5"); H, W = 312030271703261440, 312030267408341504; print(len(g), "Gaia stars")
for ob, f, zp in (("00047961/00047961002", "sw00047961002uuu", 19.36), ("00082382/00082382001", "sw00082382001uw2", 19.11)):
    def get(x): c = requests.get(f"https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:SWIFT/url/missions/swift_uvot/{ob}/{f}{x}", timeout=200).content; return fits.open(io.BytesIO(gzip.decompress(c) if x.endswith("gz") else c))
    S, E = get("_sk.img"), get("_ex.img.gz")
    for i in range(1, len(S)):
        h = S[i].header; yr = 2000 + (h["TSTART"] / 86400 + 51910 - 51544.5) / 365.25; a, x_ = S[i].data.astype(float), E[i].data.astype(float); sc = abs(h["CDELT2"]) * 3600; pr = g.assign(ra=g.ra + (yr - 2017.5) * g.pmra.fillna(0) / 3.6e6 / np.cos(np.radians(g.dec)), dec=g.dec + (yr - 2017.5) * g.pmdec.fillna(0) / 3.6e6); X, Y = WCS(h).all_world2pix(pr.ra, pr.dec, 0); YY, XX = np.mgrid[:a.shape[0], :a.shape[1]]; pr["x"], pr["y"] = X, Y
        def ap(x, y, r, dat=a):
            n = int(r / sc + 3); s = np.s_[max(int(y) - n, 0):int(y) + n + 2, max(int(x) - n, 0):int(x) + n + 2]; q = 5; yy, xx = YY[s][..., None, None] + (np.arange(q)[:, None] - 2) / q, XX[s][..., None, None] + (np.arange(q) - 2) / q; m = (np.hypot(xx - x, yy - y) < r / sc).mean((2, 3)); return (dat[s] * m).sum(), m.sum()
        # shift of the image against Gaia: bright isolated stars
        def cen(x, y, r=3.):
            for _ in range(8): n = int(r / sc + 2); s = np.s_[int(y) - n:int(y) + n + 2, int(x) - n:int(x) + n + 2]; m = np.hypot(XX[s] - x, YY[s] - y) < r / sc; d = a[s] * m; b = 0; x, y = (d * XX[s]).sum() / max(d.sum(), 1), (d * YY[s]).sum() / max(d.sum(), 1)
            return x, y, d.sum()
        D = [];
        for r in pr.itertuples():
            if not (30 < r.x < a.shape[1] - 30 and 30 < r.y < a.shape[0] - 30) or r.source_id in (H, W): continue
            if (np.hypot(pr.x - r.x, pr.y - r.y) * sc < 12).sum() > 1: continue
            u, v, n = cen(r.x, r.y)
            if n > 80 and np.hypot(u - r.x, v - r.y) * sc < 2: D.append((u - r.x, v - r.y, n, r.source_id, r.bp - r.rp, r.g, ap(u, v, 3)[0], ap(u, v, 5)[0], ap(u, v, 5.9 + 3)[0] - ap(u, v, 5.9 - 3)[0], ap(u, v, 12)[0] - ap(u, v, 9)[0], ap(u, v, 12)[1] - ap(u, v, 9)[1]))
        D = pd.DataFrame(D, columns="dx dy n id c g a3 a5 ann sky ns".split()); D = D[D.n < 5000]; dx, dy = D.dx.median(), D.dy.median(); 
        hh, ww = pr[pr.source_id == H].iloc[0], pr[pr.source_id == W].iloc[0]; e0 = ap(hh.x, hh.y, 3, x_)[0] / ap(hh.x, hh.y, 3)[1]
        sk = []; rg = np.random.default_rng(0)
        for _ in range(60): p = rg.uniform(0, 2 * np.pi); xx, yy = hh.x + 22 / sc * np.cos(p), hh.y + 22 / sc * np.sin(p); s0, n0 = ap(xx, yy, 3); sk.append(s0 / n0)
        b = np.median(sk); n3 = np.pi * (3 / sc) ** 2; net = lambda r: 1; q = D[(D.n > 300)]; bg = lambda r: r.sky / r.ns; fr = np.array([(r.a3 - bg(r) * n3) / max(r.a5 - bg(r) * n3 * 25 / 9, 1) for r in q.itertuples()]); wing = np.array([(r.ann - bg(r) * np.pi * (8.9 ** 2 - 2.9 ** 2) / sc ** 2) / (8.9 ** 2 - 2.9 ** 2) * 9 / max(r.a3 - bg(r) * n3, 1) for r in q.itertuples()]); f35, w0 = np.median(fr), max(np.median(wing), 0)
        cx = [(cen(r.x + dx, r.y + dy, 2.2)) for r in (hh, ww)]; A = np.array([ap(c[0], c[1], 3)[0] - b * n3 for c in cx]); er = np.sqrt(A + b * n3); T = np.linalg.solve([[1, w0], [w0, 1]], A); R = T / f35 / e0; cl = lambda c: -np.log(1 - c * .01132) / .01132 / (1 - .0157)
        off = [((c[0] - r.x - dx) * -sc, (c[1] - r.y - dy) * sc) for c, r in zip(cx, (hh, ww))]
        print(f"{f[-3:]} {yr:.2f} exp {e0:.0f} s; {len(D)} field stars, {len(q)} bright; image shift {dx * sc:.2f} {dy * sc:.2f}, scatter {1.48 * np.median(abs(D.dx - dx)) * sc:.2f} {1.48 * np.median(abs(D.dy - dy)) * sc:.2f}; share 3/5 arcsec {f35:.2f}, wing of neighbour {w0:.3f}")
        print("   counts in 3 arcsec", A.round(0), "+-", er.round(0), "rate", R.round(3), "mag AB host, wide:", (zp - 2.5 * np.log10(R)).round(2), "with coincidence loss", (zp - 2.5 * np.log10(cl(R))).round(2), "+-", (1.086 * er / T).round(2), "| host - wide", round(-2.5 * np.log10(R[0] / R[1]), 2))
        print("   place minus Gaia (east, north, arcsec): host %.2f %.2f, wide %.2f %.2f; host relative to wide %.2f %.2f; centroid error about %.2f" % (*off[0], *off[1], off[0][0] - off[1][0], off[0][1] - off[1][1], 1.1 / np.sqrt(A.min())))
        z = D[(D.c > 1.8) & (D.g < 17)]; print("   red stars in the field (BP-RP, G, rate mag):", [(round(r.c, 1), round(r.g, 1), round(zp - 2.5 * np.log10(max(r.a3 - bg(r) * n3, 1) / f35 / e0), 1)) for r in z.itertuples()][:8])
        c = pr[(pr.bp - pr.rp > 1.9) & (pr.g < 16.5)]; print("   forced on red stars:", [(round(r.bp - r.rp, 2), round(r.g, 1), round((ap(r.x + dx, r.y + dy, 3)[0] - b * n3) / f35 / e0, 4)) for r in c.itertuples() if 20 < r.x < a.shape[1] - 20 and 20 < r.y < a.shape[0] - 20 and r.source_id not in (H, W)][:12])
