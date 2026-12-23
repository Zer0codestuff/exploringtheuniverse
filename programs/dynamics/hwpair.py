"""Goal E (c): share of white dwarfs with a wide main sequence companion, heavy (0.95 to 1.2) against normal (0.55 to 0.70 Msun), 100 to 10,000 AU. hwpair.py blind | open
`blind` shows normal white dwarfs only and the counts expected for the heavy ones. Rules are in LOG.md (00:05 and 00:47)."""
import sys, glob, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]
from scipy.spatial import cKDTree; from scipy.stats import poisson, gamma
import hwwide as W
D = "data/dynamics/hw/"; SB = W.SB; NB = len(SB) - 1; g = np.random.default_rng(7); TH = 2.0; SH = [(.4, 0), (-.4, 0), (0, .4), (0, -.4), (.8, 0), (-.8, 0), (0, .8), (0, -.8)]
uv = lambda ra, de: np.c_[np.cos(np.radians(de)) * np.cos(np.radians(ra)), np.cos(np.radians(de)) * np.sin(np.radians(ra)), np.sin(np.radians(de))]
def stars():
    """gaia_source stars plus the binaries whose gaia_source parallax is null (acceleration solution or orbit)"""
    s = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(D + "s5/*.parquet"))]); a = pd.read_parquet("data/dynamics/vol/accphot.parquet"); a = a[a.plx_gs.isna()]
    import pyarrow.parquet as pq, pyarrow.compute as pc; o = []; ids = set(a.source_id)
    for b in pq.ParquetFile("data/dynamics/nssbulk/NssAccelerationAstro.parquet").iter_batches(batch_size=200000, columns=["source_id", "parallax", "parallax_error", "pmra", "pmra_error", "pmdec", "pmdec_error"]): b = b.filter(pc.greater(b["parallax"], 4.8)); o.append(b.to_pandas())
    a = a.drop(columns=["pmra", "pmdec"]).merge(pd.concat(o).drop_duplicates("source_id"), on="source_id"); s = pd.concat([s, a[[c for c in s.columns if c in a]]]).drop_duplicates("source_id"); print("stars", len(s), "of these binaries without a gaia_source parallax", len(a), flush=True)
    s["MG"] = s.phot_g_mean_mag + 5 * np.log10(s.parallax / 100); s["wd"] = s.MG > np.where(s.bp_rp.notna(), 3.2 * s.bp_rp.fillna(0) + 9.5, 99); return s[s.phot_g_mean_mag < 20.5].reset_index(drop=True)
def pairs(d, s, tr, dra=0, dde=0):
    de = d.dec + dde; ra = d.ra + dra / np.cos(np.radians(de.clip(-89, 89))); I = tr.query_ball_point(uv(ra, de), np.radians(d.rad.values)); i = np.repeat(np.arange(len(d)), [len(x) for x in I]); j = np.concatenate([np.array(x, int) for x in I if len(x)]); a, b = d.iloc[i].reset_index(drop=True), s.iloc[j].reset_index(drop=True)
    th = 2 * np.degrees(np.arcsin(np.linalg.norm(uv(ra.values[i], de.values[i]) - uv(b.ra, b.dec), axis=1) / 2)) * 3600; plx = np.where(b.parallax_error < a.ePlx, b.parallax, a.Plx); sep = th / a.Plx * 1000; dp = np.abs(b.parallax - a.Plx) / np.sqrt(b.parallax_error**2 + a.ePlx**2 + .05**2 + (.02 * a.Plx)**2); dm = np.hypot(b.pmra - a.pmRA, b.pmdec - a.pmDE); em = np.sqrt(b.pmra_error**2 + a.epm**2 + .1**2); vmax = 2.1 * np.sqrt(1000 / sep) * 1.3 * a.Plx / 4.7405 + 3 * em + .5
    k = (th > TH) & (dp < 3) & (dm < vmax) & ~b.wd & (b.phot_g_mean_mag < 19.5) & sep.between(SB[0], SB[-1]) & (b.source_id.values != a.self.values); return pd.DataFrame(dict(w=i[k], sep=sep[k], th=th[k], G2=b.phot_g_mean_mag[k], MG2=b.MG[k], sid=b.source_id[k]))
def table(mode, s=None, th=2., cut=None, tag=""):
    global TH; TH = th; d = pd.read_parquet(D + "wd_sample.parquet"); d = (cut(d) if cut else d).reset_index(drop=True); print("\n==", tag or "main", flush=True); s = stars() if s is None else s; tr = cKDTree(uv(s.ra, s.dec)); h, i = tr.query(uv(d.ra, d.dec)); ok = (np.degrees(h) * 3600 < 1.) & (np.abs(s.phot_g_mean_mag.values[i] - d.Gmag) < .5); m = s.iloc[i].reset_index(drop=True); d["self"] = np.where(ok, m.source_id, 0)
    d["ePlx"] = np.where(ok, m.parallax_error, np.interp(d.Gmag, [15, 17, 18, 19, 20], [.04, .07, .12, .22, .45])); d["epm"] = np.where(ok, np.hypot(m.pmra_error, m.pmdec_error) / 2**.5, d.ePlx * 1.05)
    for a, b in (("Plx", "parallax"), ("pmRA", "pmra"), ("pmDE", "pmdec")): d[a] = np.where(ok, m[b], d[a])
    print("white dwarfs found again in DR4: %.3f heavy, %.3f normal" % (ok[d.heavy].mean(), ok[~d.heavy].mean()), flush=True)
    R = pairs(d, s, tr); R = R.sort_values("sep").drop_duplicates("w"); C = pd.concat([pairs(d, s, tr, *x) for x in SH]); H = d.heavy.values; dis = 1000 / d.Plx.values
    X = np.c_[np.digitize(dis, [40, 60, 80, 100, 125, 150, 175]), np.digitize(d.Gmag, [16, 17, 18, 18.5, 19, 19.5])]; key = X[:, 0] * 10 + X[:, 1]; w = np.ones(len(d))
    for k in np.unique(key): a, b = (key == k) & H, (key == k) & ~H; w[b] = a.sum() / b.sum() if b.sum() else 0
    lost = [k for k in np.unique(key[H]) if not ((key == k) & ~H).any()]; print("heavy", H.sum(), "normal", (~H).sum(), "cells without a normal one", len(lost), "effective normal %.0f" % (w[~H].sum()**2 / (w[~H]**2).sum())); out = []
    for lo, hi, n in [(a, b, None) for a, b in zip(SB[:-1], SB[1:])] + [(100, 800, "RULE"), (800, 10000, "outer")]:
        can = lambda x: dis[x] * TH < x.shape[0] * 0 + 1e9
        def share(who, rr, m=1.):      # companion share summed over bins; a white dwarf counts in a bin only if the inner edge is wider than TH
            t = v = 0.; N = 0
            for a_, b_ in zip(SB[:-1], SB[1:]):
                if a_ < lo or b_ > hi: continue
                e = who & (dis * TH < a_); den = w[e].sum(); z = rr[rr.sep.between(a_, b_)]; z = z[e[z.w.values]]; ww = w[z.w.values]; t += ww.sum() / max(den, 1e-9) / m; v += (ww**2).sum() / max(den, 1e-9)**2 / m**2; N += len(z)
            return t, v, N
        fn, vn, nn = share(~H, R); cn, vcn, _ = share(~H, C, len(SH)); nh = (H & (dis * TH < lo)).sum(); fh, vh, kh = share(H, R); ch, _, _ = share(H, C, len(SH)); l = f"{lo:5d} to {hi:5d} AU {n or '':5s}: heavy usable {nh:5d} | normal {nn:4d} pairs, share {100 * fn:.2f}% (chance {100 * cn:.2f}%)"
        if mode == "blind": print(l, "| expected heavy pairs if R = 1: %.1f" % (kexp(H, R, C, w, dis, lo, hi, len(SH)))); continue
        x0 = kexp(H, R, C, w, dis, lo, hi, len(SH)); xc = kexp(H, C, C, w, dis, lo, hi, len(SH)) / len(SH); ck = sum((C.sep.between(a_, b_) & (H & (dis * TH < a_))[C.w.values]).sum() for a_, b_ in zip(SB[:-1], SB[1:]) if a_ >= lo and b_ <= hi) / len(SH); net = x0 - xc
        z = R[R.sep.between(lo, hi) & (~H)[R.w.values]]; rel = np.sqrt((w[z.w.values]**2).sum()) / max(w[z.w.values].sum(), 1e-9); B = (g.gamma(kh + .5, size=20000) - ck) / (net * g.normal(1, rel, 20000)); q = np.percentile(B, [2.5, 97.5]); out.append((lo, hi, kh, net, (kh - ck) / net, *q))
        print(l, "| heavy %d pairs (chance %.1f), expected %.1f +- %.1f if R = 1 | R = %.2f (95%%: %.2f to %.2f)" % (kh, ck, net, net * rel, (kh - ck) / net, *q))
    if mode == "open" and not tag: d.assign(weight=w)[["GaiaEDR3", "self", "ra", "dec", "Plx", "pmRA", "pmDE", "Gmag", "TeffH", "MassH", "heavy", "weight"]].to_parquet(D + "wd_weight.parquet"); R.assign(heavy=H[R.w.values], GaiaEDR3=d.GaiaEDR3.values[R.w.values], MassH=d.MassH.values[R.w.values], Teff=d.TeffH.values[R.w.values], plx=d.Plx.values[R.w.values]).to_parquet(D + "pairs.parquet")
    return out
def kexp(H, R, C, w, dis, lo, hi, m):
    t = 0
    for a_, b_ in zip(SB[:-1], SB[1:]):
        if a_ < lo or b_ > hi: continue
        e = ~H & (dis * TH < a_); f = w[e].sum(); z = R[R.sep.between(a_, b_)]; t += (H & (dis * TH < a_)).sum() * w[z.w.values[e[z.w.values]]].sum() / max(f, 1e-9)
    return t
if __name__ == "__main__":
    s = stars(); table(sys.argv[1], s)
    if sys.argv[1] == "open" and "main" not in sys.argv:
        for th in (3., 4.): table("open", s, th, tag=f"separation above {th:.0f} arcsec")
        table("open", s, cut=lambda d: d[d.TeffH > 10000], tag="hotter than 10,000 K"); table("open", s, cut=lambda d: d[d.TeffH < 12000], tag="cooler than 12,000 K"); table("open", s, cut=lambda d: d[(d.MassH < .7) | (d.MassH > 1.05)], tag="heavy above 1.05"); table("open", s, cut=lambda d: d[(d.MassHe.between(.5, .68) & ~d.heavy) | ((d.MassHe > .9) & d.heavy)], tag="helium masses agree"); table("open", s, cut=lambda d: d[d.Plx > 10], tag="within 100 pc")
