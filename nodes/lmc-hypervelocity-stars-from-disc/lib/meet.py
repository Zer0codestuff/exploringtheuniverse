"""Blind search for places and times in the LMC disc where the orbits of several outward stars meet (star clusters that eject stars). Statistic, bins and threshold were fixed before the first run."""
import numpy as np, pandas as pd, astropy.units as u; from numba import njit, prange; from astropy.coordinates import SkyCoord; from scipy.ndimage import gaussian_filter
import lmcsim as L, model as M
K = 4.74047; C, NX, NT, DT = .4, 30, 30, 5.; TMAX = NT * DT; FG = np.array([.01, .02, .03, .045, .06, .08, .1, .13, .17, .22, .3, .4, .6])
@njit(cache=True, parallel=True, fastmath=True)
def hist(x0, v0, w0, tl, ns, dt, m, P, W, S, U, F, p, nz, e1, e2, vrot):
    """origin density of every star in disc coordinates that rotate with the disc (today's place) and time"""
    H = np.zeros((ns, NT, NX, NX)); Q = np.zeros(ns); n = len(x0) // ns
    for s in prange(ns):
        a, x, v = np.zeros(3), np.zeros(3), np.zeros(3); Hs = H[s]
        for j in range(s * n, (s + 1) * n):
            if w0[j] <= 0: continue
            for q in range(3): x[q], v[q] = x0[j, q], v0[j, q]
            i = 0; h_ = -dt * L.KP; L.acc(x, 0, m, P, S, F, p, nz, a)
            while i * dt < tl[j] and i * dt < TMAX - dt:
                for q in range(3): v[q] += .5 * h_ * a[q]; x[q] += h_ * v[q]
                i += 1; L.acc(x, i, m, P, S, F, p, nz, a)
                for q in range(3): v[q] += .5 * h_ * a[q]
                d0, d1, d2 = x[0] - P[i, 0], x[1] - P[i, 1], x[2] - P[i, 2]; r2 = d0*d0 + d1*d1 + d2*d2
                c0, c1, c2 = x[0] - S[i, 0], x[1] - S[i, 1], x[2] - S[i, 2]; q2 = c0*c0 + c1*c1 + c2*c2; u0, u1, u2 = v[0] - U[i, 0], v[1] - U[i, 1], v[2] - U[i, 2]
                if q2 < 16:
                    z = np.sqrt(u0*u0 + u1*u1 + u2*u2)
                    if 100 < z < 450: Q[s] += w0[j] * dt * max(1 - i * dt / tl[j], 0.) * np.exp(-.5 * q2) * (z / 200)**-2      # runaway from the SMC
                if r2 > 72:
                    if d0 * (v[0] - W[i, 0]) + d1 * (v[1] - W[i, 1]) + d2 * (v[2] - W[i, 2]) < 0 and q2 > 16 and c0 * u0 + c1 * u1 + c2 * u2 < 0: break      # already past both Clouds (time runs backwards)
                    continue
                h = d0 * nz[0] + d1 * nz[1] + d2 * nz[2]
                if abs(h) > 1.2: continue
                e0, f0, g0 = d0 - h * nz[0], d1 - h * nz[1], d2 - h * nz[2]; R = np.sqrt(e0*e0 + f0*f0 + g0*g0) + 1e-6; om = -vrot * min(R / 2.5, 1.) / R
                z = np.sqrt((v[0] - W[i, 0] - om * (nz[1] * g0 - nz[2] * f0))**2 + (v[1] - W[i, 1] - om * (nz[2] * e0 - nz[0] * g0))**2 + (v[2] - W[i, 2] - om * (nz[0] * f0 - nz[1] * e0))**2)
                if z < 150 or z > 800: continue
                X, Y = d0 * e1[0] + d1 * e1[1] + d2 * e1[2], d0 * e2[0] + d1 * e2[1] + d2 * e2[2]; c, s_ = np.cos(om * i * dt * L.KP), np.sin(om * i * dt * L.KP); X, Y = X * c - Y * s_, X * s_ + Y * c
                a0, a1, a2 = int(i * dt / DT), int(np.floor(X / C)) + NX // 2, int(np.floor(Y / C)) + NX // 2
                if 0 <= a1 < NX and 0 <= a2 < NX: Hs[a0, a1, a2] += w0[j] * dt * max(1 - i * dt / tl[j], 0.) * np.exp(-.5 * (h / .4)**2) * (z / 200)**-5
    return H, Q
class Meet:
    def __init__(o, s, runs, g, n=3000000):
        o.s = s; o.hand = np.sign(np.cross(s.e1, s.e2) @ s.nz); q = SkyCoord(l=[0, 90, 0] * u.deg, b=[0, 0, 90] * u.deg, distance=1 * u.kpc, frame="galactic").transform_to(s.fr).cartesian.xyz.value.T; z = SkyCoord(l=0 * u.deg, b=0 * u.deg, distance=1e-9 * u.kpc, pm_l_cosb=0 * u.mas / u.yr, pm_b=0 * u.mas / u.yr, radial_velocity=0 * u.km / u.s, frame="galactic").transform_to(s.fr); o.X0 = z.cartesian.xyz.value; o.V0 = z.velocity.d_xyz.to_value(u.km / u.s); o.R = q - o.X0
        x = (np.arange(NX) + .5 - NX / 2) * C; xx, yy = np.meshgrid(x, x, indexing="ij"); o.x = x; o.inn = np.hypot(xx, yy) < 5.2; pr = np.exp(-np.hypot(xx, yy) / s.RD); o.prior = pr / pr.sum() / NT
        class Rec(L.Sim): pass
        r = Rec.__new__(Rec); r.__dict__.update(s.__dict__); top = o
        def launch(kind, N, sp, g_, k0, off=(0, 0, 0)):
            un = g_.normal(size=(N, 3)); un /= np.linalg.norm(un, axis=1)[:, None]; r = 6.5 * np.sqrt(g_.uniform(0, 1, N)); a = g_.uniform(0, 2 * np.pi, N); d = r[:, None] * (np.cos(a)[:, None] * s.e1 + np.sin(a)[:, None] * s.e2)      # even over the disc, so that every cell is measured
            x, v = s.P[k0] + d + g_.normal(0, .3, N)[:, None] * s.nz, s.W[k0] - s.vrot * (np.minimum(r / 2.5, 1) / r)[:, None] * np.cross(s.nz, d) + un * sp[:, None]; top.birth = top.place(x - s.P[k0], k0 * s.dt), k0 * s.dt; return x, v
        r.launch = launch; A, B = np.zeros((NT, NX, NX)), np.zeros((NT, NX, NX))
        for _ in range(3):
            d, _s = runs(r, "disc", 150, 800, n // 3, g, pw=-3.); (X, Y), t = o.birth; ed = [np.arange(NT + 1) * DT, (np.arange(NX + 1) - NX / 2) * C, (np.arange(NX + 1) - NX / 2) * C]; B += np.histogramdd(np.c_[t, X, Y], ed)[0]; d = outward(d); A += np.histogramdd(np.c_[t[d.index], X[d.index], Y[d.index]], ed)[0]
        # B counts ejections of stars still alive; the lifetime is part of the origin density of each star, so the detectability uses stars alive today relative to all: life share by time
        A, B = (gaussian_filter(q, (1, 1.5, 1.5)) for q in (A, B)); al = B.sum((1, 2)); o.sel = np.where(B > 0, A / np.maximum(B, 1e-9), 0) * (al / al.max())[:, None, None]; o.sel = np.maximum(o.sel, .03 * o.sel.max())
    def place(o, d, t):
        s = o.s; X, Y = d @ s.e1, d @ s.e2; R = np.hypot(X, Y) + 1e-6; om = -s.vrot * np.minimum(R / 2.5, 1) / R * t * L.KP * o.hand; return X * np.cos(om) - Y * np.sin(om), X * np.sin(om) + Y * np.cos(om)
    def density(o, d, g, N=30000):
        """d: gl, gb, ml, mb, ep, G, rv (nan if unknown). Origin density per star"""
        s = o.s; n = len(d); r = lambda c: np.repeat(d[c].values, N); h, el, eb = M.vec(r("gl"), r("gb")); D = np.tile((np.arange(N) + .5) / N, n) * 40 + 32; rv = np.where(np.isfinite(r("rv")), r("rv") + 15 * g.normal(size=n * N), g.uniform(-150, 750, n * N)); e = r("ep"); pm = (r("ml") + e * g.normal(size=n * N))[:, None] * el + (r("mb") + e * g.normal(size=n * N))[:, None] * eb
        x = (h * D[:, None]) @ o.R + o.X0; v = (K * D[:, None] * pm + rv[:, None] * h) @ o.R + o.V0; MG = r("G") - .2 - 5 * np.log10(D * 100); m = 2 * 10**((1.6 - MG) / 8); w = (D / 50)**4 * (m > 2) * (m < 12) * (m / 3)**-1.3 * np.where(np.isfinite(r("rv")), 1 / 900., 1.)
        y, q = x - s.P[0], v - s.W[0]; tt = (y * q).sum(1) / (q**2).sum(1); far = np.linalg.norm(y - q * tt[:, None], axis=1); ys, qs = x - s.S[0], v - s.U[0]; ts = (ys * qs).sum(1) / (qs**2).sum(1); fs = np.linalg.norm(ys - qs * ts[:, None], axis=1); w = np.where((far < 14) & (tt > 0) | (fs < 8) & (ts > 0), w, 0); return hist(np.ascontiguousarray(x), np.ascontiguousarray(v), w, M.life(m), n, s.dt, s.m, s.P, s.W, s.S, s.U, s.F, s.p, s.nz * o.hand, s.e1, s.e2, s.vrot * o.hand)
    def level(o, real, g, n=600):
        """density of the disc stars averaged over the search window: sets the scale of the background (even over the window, 27 of 109 stars)"""
        q = real.sample(n, replace=True, random_state=1).reset_index(drop=True); c = SkyCoord(l=g.uniform(0, 360, 40000) * u.deg, b=np.degrees(np.arcsin(g.uniform(-1, 1, 40000))) * u.deg, frame="galactic"); z = M.obs(pd.DataFrame(dict(gl=c.l.deg, gb=c.b.deg, ra=c.icrs.ra.deg, dec=c.icrs.dec.deg, ml=0., mb=0.))); z = z[z.th.between(5, 30) & (z.ds > M.SMC)].iloc[:n]; q["gl"], q["gb"], q["th"] = z.gl.values, z.gb.values, z.th.values; q["v"] = np.sqrt(g.uniform(240**2, 600**2, n)); q["phi"] = g.uniform(-20, 20, n); q["rv"] = np.nan; q = aim(q, q.v.values, np.radians(q.phi.values)); H, Q = o.density(q, g, 15000); o.Z = ((H * o.prior).sum((1, 2, 3)) / (o.sel * o.prior).sum()).mean(); o.ZS = Q.mean()
    def scan(o, H, full=False, share=(.42, .33, .25)):
        """TS maps: A = one place and one 10 Myr window, B = one place at any time to 100 Myr. share: disc runaways, SMC runaways and background among the 109 stars, from the fit of the counts"""
        H, Q = H; ok = (H.sum((1, 2, 3)) > 0) | (Q > 0); H = gaussian_filter(H, (0, 0, .75, .75), mode="constant")[ok]; dis = share[0] * (H * o.prior).sum((1, 2, 3)) / (o.sel * o.prior).sum() + share[1] * Q[ok] / o.ZS * o.Z + share[2] * o.Z; out = {}
        for k in "AB":
            if k == "A": h = H[:, :-1] + H[:, 1:]; e = o.sel[:-1] + o.sel[1:]
            else: h = H[:, :20].sum(1)[:, None]; e = o.sel[:20].sum(0)[None]
            r = h / e / dis[:, None, None, None]; T = np.stack([2 * np.log1p(f * (r - 1)).sum(0) for f in FG]); i = T.argmax(0); T = np.where(o.inn, T.max(0), 0); b = np.unravel_index(T.argmax(), T.shape); f = FG[i[b]]; q = r[(slice(None), *b)]; mem = np.zeros(len(ok)); mem[ok] = f * q / (1 - f + f * q); out[k] = dict(TS=T[b], t=(b[0] + 1) * DT if k == "A" else np.nan, x=o.x[b[1]], y=o.x[b[2]], f=f, n=mem.sum(), mem=mem, **(dict(map=T) if full else {}))
        return out
def outward(d): d = M.inside(d); return d[d.v.between(240, 600) & (np.abs(d.phi) < 20) & d.th.between(5, 30)]
def aim(a, v, ph): n, el, eb = M.vec(a.gl.values, a.gb.values); w = (n @ M.n0)[:, None] * n - M.n0; w /= np.linalg.norm(w, axis=1)[:, None]; p = np.cross(n, w); f = 1 / (n @ M.n0); x = v * np.cos(ph) / K / M.D0 * f + w @ M.VL / K / M.D0 * f; y = v * np.sin(ph) / K / M.D0 * f + p @ M.VL / K / M.D0 * f; q = x[:, None] * w + y[:, None] * p; a["ml"], a["mb"] = (q * el).sum(1), (q * eb).sum(1); return a
def shuffled(a, g, block=9):
    """(v, phi) exchanged between stars of similar distance from the LMC, random sign of phi"""
    a = a.sort_values("th").reset_index(drop=True).copy(); i = np.arange(len(a)); off = g.integers(block)
    for b in range(-1, len(a) // block + 1): k = np.where((i + off) // block == b)[0]; i[k] = g.permutation(i[k])
    return aim(a, a.v.values[i], np.radians(a.phi.values[i]) * g.choice([-1, 1], len(a)))
def on_sky(o, x, y):
    """sky position today of a place in the disc"""
    c = SkyCoord(o.s.fr.realize_frame(SkyCoord(*((o.s.P[0] + x * o.s.e1 + y * o.s.e2) * u.kpc), frame=o.s.fr).data)).icrs; return c.ra.deg, c.dec.deg
COL = ["gl", "gb", "ml", "mb", "ep", "G", "rv", "th", "v", "phi"]
class Mocks:
    """as many runaways of the fitted model as there are outward stars above the mirror field, plus the mirror stars; velocities known for the same number of stars at the same magnitudes"""
    def __init__(o, lm, mi, F, W, stars, g):
        o.near = pd.concat([outward(F.near[c]).assign(w=W[i] / (F.D[i].sum() if i < 5 else F.S.sum())) for i, c in enumerate([*M.CL, "smc"])]); o.eo = stars[stars.field == "lmc"].sort_values("G"); o.lm, o.mi, o.g = lm, mi, g
    def __call__(o):
        m = o.near.sample(len(o.lm) - len(o.mi), weights="w", random_state=int(o.g.integers(1 << 31))).copy(); m["ep"] = o.eo.ep.values[(np.searchsorted(o.eo.G.values, m.G) + o.g.integers(-30, 31, len(m))).clip(0, len(o.eo) - 1)]; k = np.zeros(len(m), bool)
        for q in o.lm.G[o.lm.rv.notna()]: k[np.where(k, 99, np.abs(m.G.values - q)).argmin()] = True
        m["rv"] = np.where(k, m.rv.values, np.nan); return pd.concat([m[COL], o.mi[COL]], ignore_index=True)
