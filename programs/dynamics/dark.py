"""Stage 2 of the dark-companion search: what companion can bend the path of this star, and can it be a normal star?

Draw orbits (period log-uniform 3 to 400 yr, eccentricity uniform to 0.95, isotropic, phase uniform). The measured acceleration fixes the companion mass and the node of every draw, the raw epochs weight it exactly
(5 barycentric parameters marginalised), with the Jacobian to a flat prior in ln M2. Two hypotheses share the same draws and priors:
  D  no light from the companion, M2 0.02 to 200 Msun
  L  main-sequence light: a single star, or two equal stars of M2/2 (the faintest normal object of that mass), M2 below 2 M1; the photocentre is diluted inside 150 mas; outside 90 mas the residual image must allow the flux
Result: lnB = ln Z(L allowed by the image) - ln Z(D), limits on M2 under D, and the separation range."""
import os, sys, time, numpy as np, pandas as pd
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
import mlr, cdnraw as C, epveto as V, resimg as R; from gdr4 import fit
from hd7977c import like
MGg = np.linspace(-1, 17, 1800); MMg = mlr.mass(np.clip(MGg, 1, 16)); _o = np.argsort(MMg)
def MG(m): return np.interp(m, MMg[_o], MGg[_o])                        # absolute G of a main-sequence star of mass m
RATIO = .12; D = C.ROOT + "/data/dynamics/vol/"                          # aperture (90 mas) flux in the residual image over the true flux, from imgcal.py
_disk = np.hypot(*np.mgrid[-3:4, -3:4]) * R.PX < 90


def apmap(sid):
    z = R.get(sid)
    if z is None: return None
    from scipy.ndimage import convolve
    return convolve(np.nan_to_num(z["f"]), _disk.astype(float), mode="constant")


def ctrl(G, rho):
    """95th percentile of the aperture flux of single stars at this radius, as a fraction of the star's flux (table from dark_ctrl.py)."""
    global _ct
    try: _ct
    except NameError: _ct = np.load(D + "ctrl.npz")
    j = np.clip(np.searchsorted(_ct["Ge"], G) - 1, 0, len(_ct["Ge"]) - 2); return np.interp(rho, _ct["r"], _ct["q95"][j])


def infer(sid, G, plx, n=300000, seed=1, img=True, m1=None, nout=0, extra=None):
    b = C.load(sid); fl = float(V.floor(G)); f7, f9 = fit.linear(b, 2), fit.linear(b, 3); jit = max(fl, min(f9["jitter"], 4 * fl)); use = f9 if f9["lnL"] - f7["lnL"] > 6 else f7
    X = fit.design(b, 1); w, t, th = b.w.values, b.t.values, b.th.values; sg = np.hypot(b.s.values, jit); Q, _ = np.linalg.qr(X / sg[:, None]); Ri = np.linalg.pinv(X / sg[:, None]); r9 = (fit.wlsq(fit.design(b, 3), w, sg)[3], fit.wlsq(fit.design(b, 2), w, sg)[3], fit.wlsq(X, w, sg)[3])
    MG1 = G + 5 * np.log10(plx / 100); M1n = float(mlr.mass(np.clip(MG1, 1, 16))) if m1 is None else m1; rng = np.random.default_rng(seed); A0 = np.array([use["p"]["accra"], use["p"]["accdec"]]); eA = np.array([use["err"]["accra"], use["err"]["accdec"]]) * 2 + .1 * np.hypot(*A0)
    P = 10 ** rng.uniform(np.log10(3), 2.6, n); e, M0, om, ci = rng.uniform(0, .95, n), rng.uniform(0, 2 * np.pi, n), rng.uniform(0, 2 * np.pi, n), rng.uniform(-1, 1, n); M1 = M1n * rng.normal(1, .07, n); a = A0 + rng.standard_normal((n, 2)) * eA; lg = -.5 * (((a - A0) / eA) ** 2).sum(1); A = np.hypot(*a.T)
    E = M0.copy()
    for _ in range(18): E = E - .8 * (E - e * np.sin(E) - M0) / (1 - e * np.cos(E))
    x, y = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E); u, v = np.cos(om) * x - np.sin(om) * y, (np.sin(om) * x + np.cos(om) * y) * ci; pr, rh = np.hypot(u, v), 1 - e * np.cos(E); Om = np.arctan2(a[:, 0], a[:, 1]) - np.arctan2(v, u)
    K = A / plx * rh ** 3 * P ** (4 / 3) / (4 * np.pi ** 2 * pr); out = {}; rs = {}
    def run(tag, M2, amp, dl):
        """amp: photocentre semi-major axis over relative one; dl = dlnM2/dlnA"""
        k = np.isfinite(M2) & (M2 > .02) & (M2 < 200) & (dl > 0); M = M1 + M2; ar = (M * P * P) ** (1 / 3); rho = pr * ar * plx; lw = np.log(np.where(k, dl, 1)) - 2 * np.log(A) - lg; i = np.where(k)[0]
        if len(i) == 0: return None
        L, p = like(P[i], e[i], M0[i], om[i], Om[i], ci[i], ar[i], amp[i], t, np.sin(th), np.cos(th), w, sg, Q, Ri, np.zeros(1), np.zeros(1), np.full(1, 1e9), plx); return dict(i=i, L=L, lw=L + lw[i], M2=M2[i], rho=rho[i], P=P[i], p=p, e=e[i], ar=ar[i])
    M2 = K * M1 ** (2 / 3)
    for _ in range(40): M2 = K * (M1 + M2) ** (2 / 3) * .7 + .3 * M2
    q = M2 / (M1 + M2); d = run("D", M2, q, 1 / (1 - 2 / 3 * q))
    if d is None: return dict(source_id=sid, err="no draw")
    W = lambda z: (lambda m: (np.log(np.exp(z - m).sum() / n) + m))(z.max()); zD = W(d["lw"]); pD = np.exp(d["lw"] - d["lw"].max()); pD /= pD.sum(); neff = 1 / (pD ** 2).sum(); o = np.argsort(d["M2"]); cq = np.interp([.01, .05, .5, .95], np.cumsum(pD[o]), d["M2"][o]); ok = d["L"] > d["L"].max() - 5
    res = dict(source_id=sid, G=G, plx=plx, n=len(b), M1=M1n, MG1=MG1, jit=jit, floor=fl, acc=np.hypot(*A0), aphys=np.hypot(*A0) / plx, chi5=r9[2], chi7=r9[1], chi9=r9[0], chiD=-2 * d["L"].max(), neffD=neff, zD=zD, m01=cq[0], m05=cq[1], m50=cq[2], m95=cq[3], m2min=d["M2"][ok].min(), P50=np.interp(.5, np.cumsum(pD[np.argsort(d["P"])]), np.sort(d["P"])), rho05=np.interp(.05, np.cumsum(pD[np.argsort(d["rho"])]), np.sort(d["rho"])), rho50=np.interp(.5, np.cumsum(pD[np.argsort(d["rho"])]), np.sort(d["rho"])), pa=np.degrees(np.arctan2(*A0)) % 360)
    # luminous hypotheses
    m = apmap(sid) if img else None; Fs = 10 ** (.4 * (25.6874 - G)); res["img"] = m is not None; qg = np.linspace(.03, 2, 1500); res["fseen"] = np.nan
    if m is not None:                                                    # brightest aperture flux within 25 deg of the acceleration direction, 90 to 600 mas, and its opposite
        dpa = np.abs((R.PA - res["pa"] + 180) % 360 - 180); th_ = ctrl(G, R.RR) * Fs; s = (R.RR > 90) & (R.RR < 700) & (dpa < 25); sn = np.where(s, m / th_, -9); j = sn.argmax(); so = np.where((R.RR > 90) & (R.RR < 700) & (dpa > 155), m / th_, -9); res.update(fseen=m.flat[j] / RATIO / Fs, sseen=sn.max(), rseen=R.RR.flat[j], paseen=R.PA.flat[j], sopp=so.max())
    for tag in ("L1", "L2"):
        F = 10 ** (-.4 * ((MG(qg * M1n) if tag == "L1" else MG(qg * M1n / 2) - .7526) - MG1)); h = 1 - F / (1 + F) * (1 + qg) / qg; best = -np.inf; nn = 0
        for near in (True, False):
            g = qg / (1 + qg) ** (2 / 3) * (h if near else 1); top = g.argmax(); br = [slice(0, top + 1), slice(top, None)] if near else [slice(0, None)]; k = K / M1n ** (1 / 3)
            for s_ in br:
                gg, q2 = g[s_], qg[s_]; o_ = np.argsort(gg); qq = np.interp(k, gg[o_], q2[o_], left=np.nan, right=np.nan)
                if len(gg) < 5 or np.all(np.isnan(qq)): continue
                sl = np.abs(np.gradient(np.log(np.clip(gg, 1e-9, None)), np.log(q2))); dl = 1 / np.clip(np.interp(np.nan_to_num(qq), q2, sl), .05, None); Mx = qq * M1n; r = run(tag, Mx, qq / (1 + qq) * (np.interp(np.nan_to_num(qq), qg, h) if near else 1), dl)
                if r is None: continue
                k2 = (r["rho"] < 150) if near else (r["rho"] >= 150)
                if near is False: pass
                Fp = 10 ** (-.4 * ((MG(r["M2"]) if tag == "L1" else MG(r["M2"] / 2) - .7526) - MG1)); k2 &= Fp < (1.05 if True else 9)
                if m is not None:
                    px = np.clip(np.round(r["rho"] * np.sin(np.radians(res["pa"])) / R.PX + 50.5).astype(int), 0, 101); py = np.clip(np.round(r["rho"] * np.cos(np.radians(res["pa"])) / R.PX + 50.5).astype(int), 0, 101); seen = m[py, px] / Fs; lim = ctrl(G, r["rho"]); vis = (r["rho"] > 90) & (r["rho"] < 1100); k2 &= ~vis | (Fp * RATIO * .5 < np.maximum(seen, 0) + lim)
                if k2.any(): z = W(r["lw"][k2]); best = np.logaddexp(best, z); nn += k2.sum()
        res["z" + tag] = best; res["lnB" + tag] = best - zD
    if nout: k = rng.choice(len(pD), nout, p=pD); res["samples"] = {q: d[q][k] for q in ("M2", "P", "rho", "e", "ar", "p")}
    return res


if __name__ == "__main__":
    pass
