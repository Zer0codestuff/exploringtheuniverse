"""Round 10: a cluster that flew apart at birth (gas expulsion, 2605.05622): all stars leave the C-19 orbit at once, 12 Gyr ago, with an isotropic spread of 3, 5 or 8 km/s; no clumps."""
import sys, os; sys.argv = ["x"]; sys.path.insert(0, "programs/clusters/src"); import numpy as np, stsim as M; J, g, S = M.J, M.g, M.S
for i in range(12):
    for sg in (2, 3, 4):
        f = M.O + "C-19_expand%d_%03d.npz" % (sg, i)
        if os.path.exists(f): continue
        rng = np.random.default_rng(7000 + 10 * i + sg); N = 20000; q = rng.uniform(.9, 1.1); R = S.rot("C-19"); m = dict(M.ME["C-19"]); x_ = S.sun(np.array([m["phi1"]]), np.zeros(1), R); m["al"] = (m["al"] - x_[0][0]) * q + x_[0][0]; m["ac"] = (m["ac"] - x_[1][0]) * q + x_[1][0]; m["d"] *= q; r, p, w = M.axes(R, np.array(m["phi1"]), np.array(0.)); s = np.r_[r * m["d"] + M.SX, p * m["al"] + w * m["ac"] + r * m["vg"]][:, None]; g.pot(np.exp(M.P0), 15.62); s = J.run(s, rng.uniform(-50, 50), .5, "gd")[1][-1]; T = 12000 + rng.uniform(-300, 300); c = J.run(s, -T, .5, "gd")[1][-1]
        s = np.concatenate([c[:3] + rng.normal(0, .01, (3, N)), c[3:] + rng.normal(0, sg, (3, N))]); x, v = s[:3], s[3:]; A = J.acc(x, "gd")
        for _ in range(int(T)): v = v + A * .5; x = x + v * J.K; A = J.acc(x, "gd"); v = v + A * .5
        np.savez_compressed(f, o=np.array(M.obs(np.concatenate([x, v]), R)).astype("f4")); print(sg, i, "%.1f" % (18 * q), flush=True)
