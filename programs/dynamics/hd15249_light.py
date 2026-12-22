"""Light of the companion of HD 15249 along its predicted track (raw Gaia windows). Null = the same track rotated about the star; calibration = injected companions on rotated tracks."""
import sys, numpy as np
sys.path[:0] = ["programs/dynamics", "."]
import epimg_get as EG, epimg_fit as EF, joint as J; from hd7977 import ecc_anom
S = 4633684295458208128
def track(q, t, M1=1.08):
    P, e = np.exp(q[0]), q[1]; a, ci = q[3], q[4]; cw, sw, cO, sO = np.cos(q[5]), np.sin(q[5]), np.cos(q[6]), np.sin(q[6]); A, B, F, G = a * (cw * cO - sw * sO * ci), a * (cw * sO + sw * cO * ci), a * (-sw * cO - cw * sO * ci), a * (-sw * sO + cw * cO * ci)
    E = np.array([ecc_anom(2 * np.pi * x / P + q[2], e) for x in t]); x = np.cos(E) - e; y = np.sqrt(1 - e * e) * np.sin(E); m2 = J.m2dark(q[3] / q[11] / P ** (2 / 3), M1); k = -(M1 + m2) / m2; return k * (B * x + G * y), k * (A * x + F * y)
if __name__ == "__main__":
    import os
    if not os.path.exists(f"{EF.O}/{S}.npz"): EG.fetch([S])
    z = np.load(EF.LSF); C, sp = z["C"], z["sp"]; Sf = lambda x: np.interp(np.abs(x), np.arange(25, 600, 50), sp); s = EF.Star(S, C, Sf); H = np.load("data/dynamics/hd15249_Hipparcos.npz")["H"]; q = np.median(H[H[:, 12] > H[:, 12].max() - 6], axis=0)[:12]; X, Y = track(q, s.t)
    q = H[H[:, 12].argmax(), :12]; X, Y = track(q, s.t); print("windows", len(s.t), "transits", len(np.unique(s.d["tid"])), "scale %.2f" % s.scale, "sep range %.0f-%.0f" % (np.hypot(X, Y).min(), np.hypot(X, Y).max()))
    def flux(st, rot, sel=None):
        c, d = np.cos(rot), np.sin(rot); D = (X * c + Y * d) * np.sin(st.th) + (Y * c - X * d) * np.cos(st.th); g = st.good if sel is None else st.good & sel; k = st.comp(D)[g]; cc = (k * k).sum(); return (k * st.r[g]).sum() / cc, st.scale / np.sqrt(cc)
    f0, e0 = flux(s, 0); N = np.array([flux(s, a)[0] for a in np.radians(np.arange(20, 341, 10))]); print("flux on track %.5f +- %.5f; rotated tracks mean %.5f sd %.5f max %.5f" % (f0, e0, N.mean(), N.std(), N.max()))
    print("FoV1 %.5f FoV2 %.5f" % (flux(s, 0, s.d["fov"] == 1)[0], flux(s, 0, s.d["fov"] == 2)[0]))
    # injection: add f L(x - D) before the nuisance fit
    cb = EF.load; R = []
    for f in (.002, .005, .01, .035):
        for rot in np.radians([0, 60, 120, 180, 240, 300]):
            c, d = np.cos(rot), np.sin(rot)
            def ld(sid, *a):
                D = cb(sid); K = EF.key(D); XX, YY = track(q, D["t"]); off = (XX * c + YY * d) * np.sin(D["th"]) + (YY * c - XX * d) * np.cos(D["th"]); D["y"] = D["y"] + f * D["A"][:, None] * EF.val(C[K], D["x"] - D["x0"][:, None] - off[:, None]); return D
            EF.load = ld; t = EF.Star(S, C, Sf); X, Y = track(q, t.t); R.append((f, np.degrees(rot), flux(t, rot)[0], flux(s, rot)[0] if len(s.t) == len(t.t) else np.nan)); EF.load = cb; X, Y = track(q, s.t)
    R = np.array(R)
    for f in np.unique(R[:, 0]): k = R[:, 0] == f; print("injected %.4f recovered minus blank: %.5f +- %.5f, raw range %.5f %.5f" % (f, np.nanmean((R[:, 2] - R[:, 3])[k]), np.nanstd((R[:, 2] - R[:, 3])[k]), R[k, 2].min(), R[k, 2].max()))
