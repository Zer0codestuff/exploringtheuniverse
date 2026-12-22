"""Robustness of the HD 15249 orbit: data subsets, Hipparcos variants, injections with the same sampling. Usage: hd15249_var.py var|inj N"""
import sys, numpy as np, pandas as pd
sys.path[:0] = ["programs/dynamics", "."]
import joint as J, hd15249 as Q; from hd7977 import ecc_anom; from gdr4 import epochs as E
from concurrent.futures import ProcessPoolExecutor
rv0 = J.rvget(E.fetch([Q.S], "EPOCH_PARAMETERS_RVS_SINGLE")[Q.S]); H0 = Q.hip(); C0 = np.load("data/dynamics/hd15249_Hipparcos.npz")["H"]; best = C0[C0[:, 12].argmax(), :12]; load0 = J.C.load; X0 = [C0[i, :12] for i in np.linspace(0, len(C0) - 1, 4).astype(int)]
L0 = [x[:12] for x in np.load("data/dynamics/hd15249_GaiaastrometryRV.npz")["H"][::800]]


def sky(q, t):
    P, e = np.exp(q[0]), q[1]; a, ci = q[3], q[4]; cw, sw, cO, sO = np.cos(q[5]), np.sin(q[5]), np.cos(q[6]), np.sin(q[6]); A, B, F, G = a * (cw * cO - sw * sO * ci), a * (cw * sO + sw * cO * ci), a * (-sw * cO - cw * sO * ci), a * (-sw * sO + cw * cO * ci)
    EE = np.array([ecc_anom(2 * np.pi * x / P + q[2], e) for x in np.atleast_1d(t)]); x = np.cos(EE) - e; y = np.sqrt(1 - e * e) * np.sin(EE); K = J.VK * 2 * np.pi / P * a / q[11] / q[8] * np.sqrt(1 - ci * ci); return B * x + G * y, A * x + F * y, K * (-np.sin(EE) * sw + np.sqrt(1 - e * e) * np.cos(EE) * cw) / (1 - e * np.cos(EE))


def run(a):
    nm, sel, h, rv, sim, seed = a; b = load0(Q.S); g = np.random.default_rng(seed)
    if sel is not None: b = b[sel(b)].reset_index(drop=True)
    if sim is not None:  # a simulated system on the same epochs, scan angles, errors
        t, s, c = b.t.values, np.sin(b.th.values), np.cos(b.th.values); r, d, _ = sky(sim, t); X = J.F_.design(b, 1); p = np.array([1., -2, sim[11], 85, 57]); b = b.copy(); b["w"] = X @ p + s * r + c * d + np.hypot(b.s.values, np.exp(sim[10])) * g.standard_normal(len(t)); vz = sky(sim, rv[0])[2]; rv = (rv[0], 99 + vz + np.hypot(rv[2], .5) * g.standard_normal(len(vz)), rv[2]); T = -26.25; r, d, _ = sky(sim, T + (np.arange(8) - 3.5) * .4571); dt = (np.arange(8) - 3.5) * .4571; r1, d1, _ = sky(sim, T)
        h = h.copy(); h[:, 3] = [p[0] + p[3] * T + r1[0], p[1] + p[4] * T + d1[0], p[3] + (r * dt).sum() / 8.776, p[4] + (d * dt).sum() / 8.776]; h[:, 3] += h[:, 4] * g.standard_normal(4)
    J.C.load = lambda s: b
    o, _ = J.fit(Q.S, 13.3, 1.08, rv, H_=h, ns=1500, extra=X0 + L0 if sim is None else [sim], seed=seed); return nm, o


if __name__ == "__main__":
    N = int(sys.argv[2]); hp = H0.copy(); hp[:2, 4] = 3.; hp[2:, 4] *= 2; ty = H0.copy(); ty[2:, 3] = [82.32, 67.32]
    if sys.argv[1] == "var":
        Z = [("all", None, H0), ("Hipparcos position only", None, H0[:2]), ("Hipparcos motion only", None, H0[2:]), ("Hipparcos errors x3", None, hp), ("HIP2 motion, no Brandt calibration", None, ty), ("field of view 1", lambda b: b.fov == 1, H0), ("field of view 2", lambda b: b.fov == 2, H0), ("odd transits", lambda b: np.arange(len(b)) % 2 == 1, H0), ("even transits", lambda b: np.arange(len(b)) % 2 == 0, H0), ("before 2017.5", lambda b: b.t < 0, H0), ("after 2017.0", lambda b: b.t > -.5, H0), ("no first 6 months", lambda b: b.t > -2.4, H0)]
        Z = [z + (rv0, None, 3) for z in Z]
    else:
        lo = best.copy(); k = .70 / (best[3] / best[11] / np.exp(best[0]) ** (2 / 3)); lo[3] *= k; hi = best.copy(); Z = [("inj M2=%.2f" % J.m2dark(q[3] / q[11] / np.exp(q[0]) ** (2 / 3), 1.08), None, H0, rv0, q, 100 + i) for q in (hi, lo) for i in range(N)]
    R = []
    with ProcessPoolExecutor(1 if sys.argv[1] == "var" else 2) as ex:
        for nm, o in map(run, Z) if sys.argv[1] == "var" else ex.map(run, Z): R.append(dict(nm=nm, **o)); print("%-36s n %d lnL %.1f" % (nm, o["n"], o["lnL"]), *("%s %.2f [%.2f, %.2f]" % (k, o[k], o[k + "_lo"], o[k + "_hi"]) for k in ("P", "e", "f", "A", "m2", "plx")), "m2dark %.2f [%.2f" % (o["m2d"], o["m2d_lo"]), flush=True)
    pd.DataFrame(R).to_parquet(f"data/dynamics/hd15249_{sys.argv[1]}.parquet")
