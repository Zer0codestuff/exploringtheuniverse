"""Round 10: in which direction (sight, along as observed at a fixed 18 kpc) does a small change of the orbit inside its plane move a star at a fixed place of C-19? And the observed main axis. stplane.py"""
import sys, json; sys.argv = ["x", "none"]; sys.path.insert(0, "programs/clusters/src"); import numpy as np, ejorb as J, gdmodel as g, ststream as S, stsim as M, stjoint as Q
R = S.rot("C-19"); PH = np.array([-5., 5, 15, 25, 35])
def start(q=1.):
    m = dict(M.ME["C-19"]); x = S.sun(np.array([m["phi1"]]), np.zeros(1), R); m["al"] = (m["al"] - x[0][0]) * q + x[0][0]; m["ac"] = (m["ac"] - x[1][0]) * q + x[1][0]; m["d"] *= q; r, p, w = M.axes(R, np.array(m["phi1"]), np.array(0.)); return np.r_[r * m["d"] + M.SX, p * m["al"] + w * m["ac"] + r * m["vg"]][:, None]
def seen(tr):
    """tr (nt, 6): sight, along and across as observed with 18 kpc, distance, phi2 at the places PH; first crossing near today"""
    f1, f2, d, m1, m2, v = M.obs(tr.T, R); sx = S.sun(f1, f2, R); al, ac = S.K * 18 * m1 + sx[0], S.K * 18 * m2 + sx[1]; i0 = np.argmin(np.hypot(f1 - 10, f2) + 100 * (np.abs(d - 18) > 6)); a = b = i0
    while a > 0 and abs(f1[a - 1] - f1[a]) < 5 and f1[a] > -30 and f1[a] < 60: a -= 1
    while b < len(f1) - 1 and abs(f1[b + 1] - f1[b]) < 5 and f1[b] > -30 and f1[b] < 60: b += 1
    o = np.argsort(f1[a:b + 1]); return np.array([np.interp(PH, f1[a:b + 1][o], y[a:b + 1][o]) for y in (v, al, ac, d, f2)])
def around(s, T0=0.): t, a = J.run(s, -400, .5, "gd"); t, b = J.run(s, 400, .5, "gd"); return np.concatenate([a[::-1, :, 0], b[1:, :, 0]])
def kicks(q=1., eps=1.):
    s = start(q); base = seen(around(s)); L = np.cross(s[:3, 0], s[3:, 0]); L /= np.linalg.norm(L); t, tr = J.run(s, -8000, .5, "gd"); tr = tr[:, :, 0]; r = np.linalg.norm(tr[:, :3], axis=1); per = [i for i in range(1, len(r) - 1) if r[i] < r[i - 1] and r[i] <= r[i + 1]]; ap = [i for i in range(1, len(r) - 1) if r[i] > r[i - 1] and r[i] >= r[i + 1]]; out = {}
    def go(st, i): return seen(J.run(st[:, None], (i + 800) * .5, .5, "gd")[1][max(i - 800, 0):, :, 0]) - base
    for k in (1, 2, 3, 5, 10):
        if k <= len(per):
            i = per[k - 1]; a = tr[i].copy(); a[3:] *= 1 + eps / np.linalg.norm(a[3:]); out["kick along, pericentre %d back" % k] = go(a, i)
            a = tr[i].copy(); a[3:] += eps * a[:3] / np.linalg.norm(a[:3]); out["kick outward, pericentre %d back" % k] = go(a, i)
    c, z = np.cos(.01), np.sin(.01); rot = lambda x: x * c + np.cross(L, x) * z + L * (L @ x) * (1 - c); tb = around(s); out["orbit turned in its plane"] = seen(np.array([np.r_[rot(y[:3]), rot(y[3:])] for y in tb])) - base; return base, out, (r[ap].mean(), r[per].mean(), len(per))
if __name__ == "__main__":
    g.pot(np.exp(M.P0), 15.62)
    for q in (1., .9, 1.1):
        b, o, i = kicks(q); print("distance %.1f kpc; apocentre %.1f pericentre %.1f, pericentres in 8 Gyr %d" % (18 * q, *i)); print("phi1", PH, "orbit: sight", b[0].round(), "along", b[1].round(), "across", b[2].round(), "distance", b[3].round(1), "phi2", b[4].round(1))
        for k, y in o.items(): print("%-34s angle of the tie (deg, sight to along) %s | per 1 km/s: sight %s along %s across %s distance %s" % (k, np.degrees(np.arctan(y[1] / y[0])).round(), y[0].round(1), y[1].round(1), y[2].round(1), y[3].round(2)))
