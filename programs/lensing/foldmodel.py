"""Isothermal ellipsoid + shear for a quasar pair and one galaxy: all lens models that make the pair, and where they put the other images.
usage: foldmodel.py <sep mas> <PA of B from A deg> <flux B/A> <galaxy E, N arcsec from the photocentre> <zl> <zs> <G total> [n] [out.csv]"""
import sys, numpy as np, pandas as pd
from scipy.optimize import fsolve
from astropy.cosmology import FlatLambdaCDM
import astropy.units as u, astropy.constants as K
C = FlatLambdaCDM(70, .3)
def defl(x, y, b, q, ph, g, pg, cx, cy):
    """Deflection and potential; x = east, y = north; angles from x towards y."""
    X, Y = x - cx, y - cy; c, s = np.cos(ph), np.sin(ph); u_, v = c * X + s * Y, -s * X + c * Y; f = np.sqrt(1 - q * q); p = np.sqrt(q * q * u_ * u_ + v * v) + 1e-12
    au, av = b * q / f * np.arctan(f * u_ / p), b * q / f * np.arctanh(np.clip(f * v / p, -1 + 1e-12, 1 - 1e-12))
    ax, ay = c * au - s * av, s * au + c * av; c2, s2 = g * np.cos(2 * pg), g * np.sin(2 * pg); psi = u_ * au + v * av + .5 * (c2 * (X * X - Y * Y) + 2 * s2 * X * Y)
    return ax + c2 * X + s2 * Y, ay + s2 * X - c2 * Y, psi
def src(x, y, m): a, b, _ = defl(x, y, *m); return x - a, y - b
def mu(x, y, m, h=1e-5):
    a, b = src(x + h, y, m), src(x - h, y, m); c, d = src(x, y + h, m), src(x, y - h, m)
    return 1 / (((a[0] - b[0]) * (c[1] - d[1]) - (a[1] - b[1]) * (c[0] - d[0])) / (4 * h * h))
def images(bx, by, m, R=3.2, n=321):
    g = np.linspace(-R, R, n); X, Y = np.meshgrid(g + m[5], g + m[6]); sx, sy = src(X, Y, m); D = np.hypot(sx - bx, sy - by)
    i = (D[1:-1, 1:-1] <= np.min([D[1 + a:n - 1 + a, 1 + b:n - 1 + b] for a in (-1, 0, 1) for b in (-1, 0, 1)], 0)) & (D[1:-1, 1:-1] < .3); o = []
    for x, y in zip(X[1:-1, 1:-1][i], Y[1:-1, 1:-1][i]):
        s, _, ok, _ = fsolve(lambda p: np.subtract(src(p[0], p[1], m), (bx, by)), (x, y), full_output=True)
        if ok == 1 and np.hypot(s[0] - m[5], s[1] - m[6]) > .02 and all(np.hypot(*(s - k)) > .004 for k in o): o.append(s)
    return o
def run(sep, pa, ratio, ge, gn, zl, zs, G, n=4000, seed=1, gs=.07, rs=.15, sh=.07):
    R = np.random.default_rng(seed); e, d = np.sin(np.radians(pa)), np.cos(np.radians(pa)); fb = ratio / (1 + ratio)
    A = np.array([-e, -d]) * sep * fb / 1000; B = np.array([e, d]) * sep * (1 - fb) / 1000; out = []
    Dl, Ds, Dls = C.angular_diameter_distance(zl), C.angular_diameter_distance(zs), C.angular_diameter_distance_z1z2(zl, zs)
    T = ((1 + zl) / K.c * Dl * Ds / Dls * u.arcsec.to(u.rad) ** 2).to(u.day).value
    for _ in range(n):
        q = np.clip(1 - abs(R.normal(0, .25)), .3, .995); cx, cy = ge + R.normal(0, gs), gn + R.normal(0, gs); r0 = np.hypot(cx, cy); p0 = R.uniform(0, np.pi)
        # the condition "A and B have one source" is linear in the two shear components once b is given
        p = (r0 * R.uniform(.5, 1.7) / np.sqrt(q), p0); v = np.array(src(*A, (*p[:1], q, p0, 0, 0, cx, cy))) - src(*B, (*p[:1], q, p0, 0, 0, cx, cy)); dx, dy = A - B
        g1, g2 = np.linalg.solve([[dx, dy], [-dy, dx]], v); g, pg = np.hypot(g1, g2), .5 * np.arctan2(g2, g1) % np.pi
        if g > 4 * sh: continue
        m = (p[0], q, p[1] % np.pi, g, pg, cx, cy); a, b = mu(*A, m), mu(*B, m)
        if a * b > 0: continue                                    # must straddle the critical curve
        w = np.exp(-.5 * (np.log(abs(b / a) / ratio) / rs) ** 2 - .5 * (g / sh) ** 2) / abs(a * b) * (abs(a) + abs(b)) ** .5 * 1e3   # source-plane prior: 1/(muA muB), faint quasar counts ~ L^-1.5
        if w < 1e-6: continue
        bx, by = src(*A, m); I = images(bx, by, m); I = [i for i in I if min(np.hypot(*(i - A)), np.hypot(*(i - B))) > .02]
        t = lambda x, y: T * (.5 * ((x - bx) ** 2 + (y - by) ** 2) - defl(x, y, *m)[2]); r = dict(w=w, thE=p[0] * np.sqrt(q), q=q, pa_mass=(90 - np.degrees(p[1])) % 180, shear=g, pa_shear=(90 - np.degrees(pg)) % 180, cx=cx, cy=cy, muA=a, muB=b, nim=len(I) + 2, dtAB=t(*B) - t(*A))
        for k, i in enumerate(sorted(I, key=lambda i: -abs(mu(*i, m)))[:2], 3): r |= {f"E{k}": i[0], f"N{k}": i[1], f"mu{k}": mu(*i, m), f"G{k}": G - 2.5 * np.log10(abs(mu(*i, m)) / (abs(a) + abs(b))), f"dt{k}": t(*i) - t(*A)}
        out.append(r)
    d = pd.DataFrame(out)
    if not len(d): return d
    d["sigma"] = (np.sqrt(d.thE.values * u.arcsec.to(u.rad) / 4 / np.pi * (Ds / Dls).value) * K.c).to(u.km / u.s).value
    return d
def wq(x, w, p=(.025, .16, .5, .84, .975)): o = np.argsort(x); c = np.cumsum(w[o]); return np.interp(p, c / c[-1], x[o])
if __name__ == "__main__":
    a = [float(x) for x in sys.argv[1:9]]; d = run(*a, n=int(sys.argv[9]) if len(sys.argv) > 9 else 4000); print(len(d), "models; number of images:", d.groupby("nim").w.sum().div(d.w.sum()).round(3).to_dict())
    if len(sys.argv) > 10: d.to_csv(sys.argv[10], index=False)
    for c in ("thE", "sigma", "q", "pa_mass", "shear", "pa_shear", "muA", "muB", "dtAB", "E3", "N3", "G3", "mu3", "dt3", "E4", "N4", "G4", "mu4", "dt4"):
        z = d[np.isfinite(d[c])]; print(f"{c:9s}", np.round(wq(z[c].values, z.w.values), 3))
