"""Forward models of blue stars thrown out of the Clouds, in the observables of lmcphi.py: hvs = from the LMC centre at 500 to 1200 km/s (speed after leaving the black hole, before the LMC potential); disc = runaways from the LMC disc, 100 to 450 km/s, rotation included; smc = the same from the SMC; mid = LMC centre at 250 to 500."""
import sys, numpy as np, pandas as pd, astropy.units as u; from astropy.coordinates import SkyCoord, Galactocentric
sys.path[:0] = ["programs/dynamics"]; import lmcnear as N
from lmcyieldlib import acc, acl, G, KP
from dustmaps.sfd import SFDQuery; Q = SFDQuery("data/dust/sfd")
g = np.random.default_rng(4); T = 350; dt = .5; n = int(T / dt)
def gc(ra, dec, D, a, b, rv): q = SkyCoord(ra * u.deg, dec * u.deg, distance=D * u.kpc, pm_ra_cosdec=a * u.mas / u.yr, pm_dec=b * u.mas / u.yr, radial_velocity=rv * u.km / u.s).transform_to(Galactocentric()); return q.cartesian.xyz.to_value(u.kpc), q.velocity.d_xyz.to_value(u.km / u.s)
RD = 1.5; ML, MS = 1.5e11, 5e9; XL, VL = gc(81.28, -69.78, 49.6, 1.91, .229, 262.2); XS, VS = gc(13.2, -72.8, 62.4, .70, -1.23, 145.6)
P, S = [XL.copy()], [XS.copy()]; W, U = [VL.copy()], [VS.copy()]; x, v, s, w = XL.copy(), VL.copy(), XS.copy(), VS.copy()
for i in range(n):
    aL = lambda x: acc(x[None])[0]; aS = lambda s, x: acc(s[None])[0] + acl((s - x)[None], ML)[0]
    v -= .5 * dt * KP * aL(x); w -= .5 * dt * KP * aS(s, x); x -= dt * KP * v; s -= dt * KP * w; v -= .5 * dt * KP * aL(x); w -= .5 * dt * KP * aS(s, x); P.append(x.copy()); W.append(v.copy()); S.append(s.copy()); U.append(w.copy())
P, W, S, U = map(np.array, (P, W, S, U)); los = XL - Galactocentric().galcen_distance.to_value(u.kpc) * np.array([-1, 0, 0]); los /= np.linalg.norm(los)
# LMC disc normal: inclination 34 deg, line of nodes 139 deg (east of north); sense of rotation clockwise on the sky
i_, t_ = np.radians(34), np.radians(139); no, _ = gc(81.28, -69.77, 49.6, 0, 0, 0); ea, _ = gc(81.31, -69.78, 49.6, 0, 0, 0); no = no - XL; no /= np.linalg.norm(no); ea = ea - XL; ea /= np.linalg.norm(ea); nod = np.cos(t_) * no + np.sin(t_) * ea; per = np.cos(t_) * ea - np.sin(t_) * no; e2 = np.cos(i_) * per + np.sin(i_) * los * -1; nz = np.cross(nod, e2)
def run(kind, N0=200000, law=None):
    k0 = g.integers(1, n, N0); m = (2 ** -1.3 + g.uniform(0, 1, N0) * (12 ** -1.3 - 2 ** -1.3)) ** (-1 / 1.3); life = 1.1e4 * m ** -2.65; age = g.uniform(0, 1, N0) * life + k0 * dt; ok = age < life; un = g.normal(size=(N0, 3)); un /= np.linalg.norm(un, axis=1)[:, None]
    if kind == "smc": x = S[k0] + g.normal(0, 1, (N0, 3)); v = U[k0] + un * g.uniform(100, 450, N0)[:, None]
    elif kind == "disc":
        r = g.gamma(2, RD, N0); f = g.uniform(0, 2 * np.pi, N0); a, b = np.cos(f)[:, None], np.sin(f)[:, None]; x = P[k0] + r[:, None] * (a * nod + b * e2); v = W[k0] - 85 * np.minimum(r / 2.5, 1)[:, None] * (-b * nod + a * e2) + un * g.uniform(100, 450, N0)[:, None]
    else: lo, hi, pw = law or ((500, 1200, -1) if kind == "hvs" else (250, 500, -1)); y = g.uniform(0, 1, N0); sp = lo * (hi / lo)**y if pw == -1 else (lo**(pw + 1) + y * (hi**(pw + 1) - lo**(pw + 1)))**(1 / (pw + 1)); x = P[k0] + .05 * un; v = W[k0] + un * np.hypot(sp, np.sqrt(2 * G * ML / 12))[:, None]
    for i in range(n, 0, -1):
        a = k0 >= i
        if a.any(): f = lambda y, j: acc(y) + acl(y - P[j], ML) + acl(y - S[j], MS, 2.); v[a] += .5 * dt * KP * f(x[a], i); x[a] += dt * KP * v[a]; v[a] += .5 * dt * KP * f(x[a], i - 1)
    s = SkyCoord(Galactocentric(x=x[:, 0] * u.kpc, y=x[:, 1] * u.kpc, z=x[:, 2] * u.kpc, v_x=v[:, 0] * u.km / u.s, v_y=v[:, 1] * u.km / u.s, v_z=v[:, 2] * u.km / u.s)).icrs; D = s.distance.kpc; q = s.galactic
    MG = 1.9 - 8 * np.log10(m / 2) - .6 * age / life; ebv = Q(q); col = np.interp(np.log10(m), np.log10([2, 2.5, 3, 4, 6, 10, 12]), [.0, -.06, -.10, -.16, -.23, -.30, -.32]) + .06 * age / life + 1.2 * ebv + g.normal(0, .02, N0);
    gm = MG + 5 * np.log10(D * 100); sv = (gm + 3.3 * .04 > 17) & (gm + .13 < 20.25) & (m > 2.5) & (m < 4) & (s.dec.deg > -3) & (np.abs(q.b.deg) > 30) & (np.linalg.norm(v, axis=1) > 400) & (D > 40) & ok; global NSV; NSV = int(sv.sum())
    d = pd.DataFrame(dict(ra=s.ra.deg, dec=s.dec.deg, D=D, rv=s.radial_velocity.value, m=m, tf=k0 * dt, G=gm + 2.4 * ebv, bp_rp=col, ebv=ebv, gl=q.l.deg, gb=q.b.deg)); sg = .03 * 10 ** (.25 * np.maximum(d.G - 17, -2)); d["ml"] = q.pm_l_cosb.value + g.normal(0, sg); d["mb"] = q.pm_b.value + g.normal(0, sg)
    return obs(d[ok & (d.G < 19.5) & (d.G > 12.5) & (d.bp_rp < .03)].copy())
def obs(d):
    nn, el, eb = N.vec(d.gl.values, d.gb.values); n0 = N.n0[0]; d["th"] = np.degrees(np.arccos((nn @ n0).clip(-1, 1))); w = -(n0 - (nn @ n0)[:, None] * nn); w /= np.linalg.norm(w, axis=1)[:, None]; p = np.cross(nn, w); pm = d.ml.values[:, None] * el + d.mb.values[:, None] * eb; f = 1 / np.cos(np.radians(d.th))
    d["x"] = (pm * w).sum(1) - N.VL @ w.T / N.K / N.DL * f; d["y"] = (pm * p).sum(1) - N.VL @ p.T / N.K / N.DL * f; d["v"] = np.hypot(d.x, d.y) * N.K * N.DL / f; d["phi"] = np.degrees(np.arctan2(d.y, d.x)); r = np.radians
    d["pa"] = np.degrees(np.arctan2(np.sin(r(d.ra - 81.28)) * np.cos(r(d.dec)), np.cos(r(-69.78)) * np.sin(r(d.dec)) - np.sin(r(-69.78)) * np.cos(r(d.dec)) * np.cos(r(d.ra - 81.28)))) % 360; d["ds"] = np.degrees(np.arccos(np.clip(np.sin(r(d.dec)) * np.sin(r(-72.8)) + np.cos(r(d.dec)) * np.cos(r(-72.8)) * np.cos(r(d.ra - 13.2)), -1, 1))); return d
if __name__ == "__main__":
    R = []; b = np.arange(0, 361, 30)
    for k in ("hvs", "mid", "disc", "smc"):
        d = run(k); d["kind"] = k; R.append(d); z = d[d.th.between(4, 31) & (d.ds > 6)]; print(k, "in area", len(z), "| speed classes 120, 240, 400, 600, 1000:", np.histogram(z.v, [120, 240, 400, 600, 1000, 3000])[0] * 100 // len(z), "% | phi<20 share", (np.abs(z.phi[z.v > 240]) < 20).mean().round(2))
        for t in ((4, 10), (10, 17), (17, 24), (24, 31)): s = z[z.th.between(*t) & z.v.between(240, 650) & (np.abs(z.phi) < 20)]; print("   ", t, "signal by position angle (%% of all in area)", (np.histogram(s.pa, b)[0] * 100 / len(z)).round(1), "median G %.1f" % s.G.median())
    pd.concat(R).to_parquet("data/dynamics/lmc/model.parquet")
