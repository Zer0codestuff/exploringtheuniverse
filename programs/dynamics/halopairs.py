"""Halo wide pairs (tangential speed > 200 km/s, 1 kpc) and their chance pairs from shifted copies. Output data/dynamics/halo_pairs.parquet"""
import glob, numpy as np, pandas as pd
from scipy.spatial import cKDTree
import sys; SP, KV = (float(sys.argv[1]), float(sys.argv[2])) if len(sys.argv) > 2 else (3., 0.)   # parallax cut in sigma, extra velocity allowance in km/s (inner binaries)
F = sorted(glob.glob("data/dynamics/halo/*.parquet")); d = pd.concat([pd.read_parquet(f) for f in F], ignore_index=True)
d = d[(d.parallax_over_error if "parallax_over_error" in d else d.parallax / d.parallax_error) > 10].reset_index(drop=True)
sky = len(F) / 96; print("chunks", len(F), "stars", len(d))
G = 4.30091e-3
def xyz(ra, de): ra, de = np.radians(ra), np.radians(de); return np.c_[np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)]
def pairs(d, e, same):
    R = 3.0 / 100 ; out = []            # radians; the real cut is on separation below
    A, B = cKDTree(xyz(d.ra, d.dec)), xyz(e.ra, e.dec)
    n = A.query_ball_point(B, np.minimum(3e-3 * e.parallax.values, 0.03))   # 3 pc
    j = np.repeat(np.arange(len(e)), [len(x) for x in n]); i = np.concatenate([np.array(x, int) for x in n])
    k = i < j if same else i != j; i, j = i[k], j[k]
    a, b = d.iloc[i].reset_index(drop=True), e.iloc[j].reset_index(drop=True)
    w1, w2 = a.parallax_error**-2, b.parallax_error**-2; plx = (a.parallax * w1 + b.parallax * w2) / (w1 + w2)
    th = 2 * np.arcsin(np.linalg.norm(xyz(a.ra, a.dec) - xyz(b.ra, b.dec), axis=1) / 2); s = th * 1e3 / plx
    dp = np.abs(a.parallax - b.parallax) / np.hypot(a.parallax_error, b.parallax_error)
    pr, pd_ = a.pmra - b.pmra, a.pmdec - b.pmdec; dm = np.hypot(pr, pd_)
    sm = np.hypot(np.hypot(a.pmra_error, b.pmra_error), np.hypot(a.pmdec_error, b.pmdec_error)) / np.sqrt(2)
    geo = th * np.hypot(a.pmra, a.pmdec) * 0.5      # projection of the common motion: allowance only
    lim = np.sqrt(2 * G * 1.4 / s) * plx / 4.74 + 2 * sm + geo + KV * plx / 4.74
    ok = (dp < SP) & (dm < lim) & (s < 3) & (th > np.radians(1 / 3600))
    rv = (a.radial_velocity - b.radial_velocity).values
    return pd.DataFrame(dict(id1=a.source_id, id2=b.source_id, s=s, plx=plx, th=np.degrees(th) * 3600, g1=a.phot_g_mean_mag, g2=b.phot_g_mean_mag, drv=rv, erv=np.hypot(a.radial_velocity_error, b.radial_velocity_error)))[ok.values]
P = pairs(d, d, True)
C = []
for dd in (-1.5, -1, -.5, .5, 1, 1.5):
    e = d.copy(); e["dec"] = e.dec + dd; c = pairs(d, e, False); I = d.set_index('source_id'); u, w = I.loc[c.id1], I.loc[c.id2]; c = c[np.linalg.norm(xyz(u.ra, u.dec) - xyz(w.ra, w.dec), axis=1) > .3 * np.radians(abs(dd))]; C.append(c)
C = pd.concat(C); T = set(zip(P.id1, P.id2)) | set(zip(P.id2, P.id1)); C = C[[x not in T for x in zip(C.id1, C.id2)]]   # a wide binary shifted onto itself is not a chance pair
wt = 1 / 12        # six shifts, each pair counted twice
b = np.array([1e-3, 3e-3, .01, .02, .04, .08, .16, .32, .64, 1.0, 2.0])
o, c = np.histogram(P.s, b)[0], np.histogram(C.s, b)[0] * wt
print("s_pc      real  chance   scaled to full sky (real - chance)")
for k in range(len(o)): print(f"{b[k]:.3f}-{b[k+1]:.3f} {o[k]:5d} {c[k]:7.1f} {(o[k]-c[k])/sky:8.0f}")
q = P[(P.erv < 5)]; print("pairs with two RVs", len(q), "agree within 3 sigma + 3 km/s", int((np.abs(q.drv) < 3 * q.erv + 3).sum()), "| wider than 0.04 pc:", len(q[q.s > .04]), int((np.abs(q.drv) < 3 * q.erv + 3)[q.s > .04].sum()))
T = f"{SP:g}_{KV:g}" if len(sys.argv) > 2 else ""; P.to_parquet(f"data/dynamics/halo_pairs{T}.parquet"); np.savez(f"data/dynamics/halo_hist{T}.npz", b=b, o=o, c=c, sky=sky)
