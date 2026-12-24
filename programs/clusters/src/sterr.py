"""Round 10: own copy of the dwarf-like C-19 model of Errani+ 2022: massless stars (85 pc, 8.1 km/s) in a dark halo (Vmax 20 km/s at 1.7 kpc) that loses its mass on the C-19 orbit within 2.7 Gyr. sterr.py"""
import sys; sys.argv = ["x"]; sys.path.insert(0, "programs/clusters/src"); import os, numpy as np, stsim as M; J, g, S = M.J, M.g, M.S
RS = 1.7 / 2.163; m_ = lambda x: np.log1p(x) - x / (1 + x); GM = 20.**2 * 1.7 / m_(2.163)               # NFW: G Ms
def halo(dx, A): r = np.sqrt((dx**2).sum(0) + 1e-4); return -A * GM * m_(r / RS) / r**3 * dx * J.K
for i in range(12):
    f = M.O + "C-19_errani_%03d.npz" % i
    if os.path.exists(f): continue
    rng = np.random.default_rng(900 + i); N = 3000; T = 2700.; dt = .25; tau = rng.uniform(400, 800); q = rng.uniform(.9, 1.1); R = S.rot("C-19"); m = dict(M.ME["C-19"]); x_ = S.sun(np.array([m["phi1"]]), np.zeros(1), R); m["al"] = (m["al"] - x_[0][0]) * q + x_[0][0]; m["ac"] = (m["ac"] - x_[1][0]) * q + x_[1][0]; m["d"] *= q; r, p, w = M.axes(R, np.array(m["phi1"]), np.array(0.)); s = np.r_[r * m["d"] + M.SX, p * m["al"] + w * m["ac"] + r * m["vg"]][:, None]; g.pot(np.exp(M.P0), 15.62); s = J.run(s, rng.uniform(-150, 150), .25, "gd")[1][-1]; c = J.run(s, -T, dt, "gd")[1][::-1, :, 0]
    u = rng.random(N) * .97; rr = .085 / np.sqrt(u**(-2 / 3) - 1); d = rng.normal(size=(3, N)); X = d / np.sqrt((d**2).sum(0)) * rr; V = rng.normal(0, 8.1, (3, N))
    for _ in range(800): V += halo(X, 1.) * .125; X += V * J.K * .25; V += halo(X, 1.) * .125                                       # 200 Myr alone: settles
    k = np.sqrt((X**2).sum(0)) < 1.; X, V = X[:, k], V[:, k]; s0 = V.std(); rh = np.median(np.sqrt((X[:2]**2).sum(0))) * 1e3; X = X + c[0][:3, None]; V = V + c[0][3:, None]; A = J.acc(X, "gd") + halo(X - c[0][:3, None], 1.)
    for j in range(1, len(c)): V += A * dt / 2; X += V * J.K * dt; A = J.acc(X, "gd") + halo(X - c[j][:3, None], np.exp(-j * dt / tau)); V += A * dt / 2
    b = (np.sqrt(((X - c[-1][:3, None])**2).sum(0)) < .3).mean(); np.savez_compressed(f, o=np.array(M.obs(np.concatenate([X, V]), R)).astype("f4")); print("run %d life %.0f Myr orbit %.1f kpc: start %.1f km/s %.0f pc, still near the halo %.2f" % (i, tau, 18 * q, s0, rh, b), flush=True)
