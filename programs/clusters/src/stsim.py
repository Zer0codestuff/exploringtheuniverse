"""Round 10: predictions BEFORE opening: model streams on the mean orbits of C-19, Indus, Jhelum, ATLAS. stsim.py k n. Cases: cluster (2e4 Msun) with 0, 3, 5 percent of the halo in clumps; dwarf galaxy progenitor (1e7, 3e7 Msun, inner spread 4.8 and 6.9 km/s) without clumps."""
import sys, os, json, time, numpy as np; sys.path.insert(0, "programs/clusters/src"); import ejorb as J, gdmodel as g, gdsim as G, ststream as S
O = S.O + "sim/"; os.makedirs(O, exist_ok=True); P0 = json.load(open("data/clusters/r10/orbit.json"))[5]; ME = json.load(open(S.O + "mean.json")); CASE = {"cluster": (2e4, 0.), "clumps3": (2e4, .03), "clumps5": (2e4, .05), "dwarf7": (1e7, 0.), "dwarf3e7": (3e7, 0.), "old": (2e4, 0.), "dwarf6": (1e6, 0.), "dwarf6old": (1e6, 0.), "dwarf7old": (1e7, 0.), "oldheavy": (1e5, 0.), "oldc1": (2e4, .01), "oldc3": (2e4, .03), "oldheavyc1": (1e5, .01)}   # those after dwarf3e7: C-19 only, added after opening; distance of the orbit varied by 10 percent, "old" 11 Gyr
SX, SV = g.SX, S.AG @ S.SUN
def axes(R, f1, f2): a, b = np.radians(f1), np.radians(f2); M = S.AG @ R.T; return M @ np.array([np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)]), M @ np.array([-np.sin(a), np.cos(a), 0 * a]), M @ np.array([-np.sin(b) * np.cos(a), -np.sin(b) * np.sin(a), np.cos(b)])
def obs(s, R):
    x = (S.AG @ R.T).T @ (s[:3] - SX[:, None]); d = np.sqrt((x**2).sum(0)); f1, f2 = np.degrees(np.arctan2(x[1], x[0])), np.degrees(np.arcsin(x[2] / d)); r, p, q = axes(R, f1, f2); v = s[3:] - SV[:, None]; return f1, f2, d, (v * p).sum(0) / S.K / d, (v * q).sum(0) / S.K / d, (v * r).sum(0) + (SV[:, None] * r).sum(0)          # observed motions, velocity without the Sun
def make(n, case, seed, N=3000, T=5000., dt=.5):
    f = O + "%s_%s_%03d.npz" % (n, case, seed)
    if os.path.exists(f): return
    rng = np.random.default_rng(1000 * list(CASE).index(case) + seed + 77); M0, fs = CASE[case]; m = dict(ME[n]); R = S.rot(n); T = 11000. if "old" in case else T
    if case in list(CASE)[5:]: q_ = rng.uniform(.9, 1.1); x_ = S.sun(np.array([m["phi1"]]), np.zeros(1), R); m["d"] *= q_; m["al"] = (m["al"] - x_[0][0]) * q_ + x_[0][0]; m["ac"] = (m["ac"] - x_[1][0]) * q_ + x_[1][0]
    r, p, q = axes(R, np.array(m["phi1"]), np.array(0.)); s = np.r_[r * m["d"] + SX, p * m["al"] + q * m["ac"] + r * m["vg"]][:, None]; g.pot(np.exp(P0), 15.62); P = "gd"
    s = J.run(s, rng.uniform(-50, 50), .5, P)[1][-1]                             # place of the parent today: up to 50 Myr of flight from the observed part
    tr = J.run(s, -T, dt, P)[1][::-1, :, 0]; nt = len(tr); rel = np.sort(rng.integers(0, int(nt * .95), N)); side = rng.choice([-1, 1], N); cc = tr[rel].T; r_ = np.sqrt((cc[:3]**2).sum(0)); om = np.cross(cc[:3].T, cc[3:].T).T / r_**2; vc2 = -(J.acc(cc[:3], P) * cc[:3]).sum(0) / J.K; rj = r_ * (J.G * M0 * rng.uniform(.1, 1, N) / (2 * vc2 * r_))**(1 / 3); dx = side * cc[:3] / r_ * rj * rng.uniform(1, 1.3, N); X = cc[:3] + dx; V = cc[3:] + np.cross(om.T, dx.T).T + rng.normal(0, .6 * (M0 / 2e4)**(1 / 3), (3, N))
    a = 15.62; men = 5.4e11 * np.exp(P0) * (np.log1p(40 / a) - 40 / (40 + a)); w = []; tot = 0.
    while tot < fs * men: z = (3e6**-.9 + rng.random() * (3e8**-.9 - 3e6**-.9))**(-1 / .9); w.append(z); tot += z
    w = np.array(w); nc = len(w); rs = 1.05 * np.sqrt(w / 1e8); u = np.linspace(0, 40, 2001)[1:]; cu = np.log1p(u / a) - u / (u + a); d = rng.normal(size=(3, nc)); sx = d / np.sqrt((d**2).sum(0)) * np.interp(rng.random(nc) * cu[-1], cu, u); sv = rng.normal(0, 125., (3, nc)); act = lambda i: np.searchsorted(rel, i, side="right"); k = act(0); A = np.zeros((3, N)); As = J.acc(sx, P) if nc else None
    for i in range(nt - 1):
        if nc: sv = sv + As * dt / 2; sx = sx + sv * J.K * dt; As = J.acc(sx, P); sv = sv + As * dt / 2
        k2 = act(i)
        if k2 > k or i == 0: A[:, :k2] = J.acc(X[:, :k2], P)
        V[:, :k2] += A[:, :k2] * dt / 2; X[:, :k2] += V[:, :k2] * J.K * dt; Z = J.acc(X[:, :k2], P)
        if nc: B = np.zeros((3, k2)); G.clumps(np.ascontiguousarray(X[:, :k2]), B, sx, w, rs, B); Z = Z + B * G.KG
        A[:, :k2] = Z; V[:, :k2] += Z * dt / 2; k = k2
    np.savez_compressed(f, o=np.array(obs(np.concatenate([X, V]), R)).astype("f4"))
if __name__ == "__main__":
    k, n = int(sys.argv[1]), int(sys.argv[2]); L = [(s, c, i) for i in range(12) for s in ("C-19", "Indus", "Jhelum", "ATLAS") for c in list(CASE)[:5 if s != "C-19" else 9] if not (s in ("Indus", "Jhelum") and c in ("clumps3", "dwarf7") and i >= 6)]
    for j, z in enumerate(L):
        if j % n == k: t = time.time(); make(*z); print(*z, "%.0f s" % (time.time() - t), flush=True)
    print("DONE")
