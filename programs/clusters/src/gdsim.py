"""Round 9b: GD-1 as a dissolved cluster (2e4 Msun, 5 Gyr) in a smooth Galaxy with a random population of dark clumps. gdsim.py seed0 seed1 -> data/clusters/r10/sim/. fsub = share of the halo mass within 40 kpc in clumps of 3e6 to 3e8 Msun."""
import sys, os, json, time, numpy as np, numba as nb; sys.path.insert(0, "programs/clusters/src"); import ejorb as J, gdmodel as g
M_ = float(os.environ.get("GDM", 2e4)); O = "data/clusters/r10/sim/" if M_ == 2e4 else "data/clusters/r10/sim_light/"; os.makedirs(O, exist_ok=True); F = [0., .01, .03, .05, .1]; KG = J.K * J.G
@nb.njit(fastmath=True, cache=True)
def clumps(x, y, sx, m, rs, A):
    for i in range(x.shape[1]):
        a = b = c = 0.
        for j in range(m.size): dx, dy, dz = sx[0, j] - x[0, i], sx[1, j] - x[1, i], sx[2, j] - x[2, i]; r = np.sqrt(dx * dx + dy * dy + dz * dz) + 1e-4; f = m[j] / (r * (r + rs[j])**2); a += f * dx; b += f * dy; c += f * dz
        A[0, i] += a; A[1, i] += b; A[2, i] += c
def make(seed, n=3000, T=5000., dt=.5, M0=M_):
    rng = np.random.default_rng(seed); p = json.load(open("data/clusters/r10/orbit.json")); fs = F[seed % len(F)]; comp = [1., .4][(seed // len(F)) % 2]; g.pot(np.exp(p[5]), 15.62); P = "gd"; s = g.path(p)[0]
    c = J.run(s, 200, .5, P)[1][:, :, 0]; b = J.run(s, -200, .5, P)[1][:, :, 0]; al = np.vstack([b[::-1], c[1:]]); f1 = g.obs(al.T)[0]; f1 = np.where((np.abs(np.arange(len(f1)) - 400) < 120), f1, 999); s = al[np.argmin(abs(f1 - rng.uniform(-45, -15)))][:, None]   # place of the dissolved cluster today
    tr = J.run(s, -T, dt, P)[1][::-1, :, 0]; nt = len(tr); rel = np.sort(rng.integers(0, int(nt * .9), n)); side = rng.choice([-1, 1], n); cc = tr[rel].T; r = np.sqrt((cc[:3]**2).sum(0)); om = np.cross(cc[:3].T, cc[3:].T).T / r**2; vc2 = -(J.acc(cc[:3], P) * cc[:3]).sum(0) / J.K; rj = r * (J.G * M0 * rng.uniform(.1, 1, n) / (2 * vc2 * r))**(1 / 3); dx = side * cc[:3] / r * rj * rng.uniform(1, 1.3, n); X = cc[:3] + dx; V = cc[3:] + np.cross(om.T, dx.T).T + rng.normal(0, .6 * (M0 / 2e4)**(1 / 3), (3, n))
    mh = 5.4e11 * np.exp(p[5]); a = 15.62; men = mh * (np.log1p(40 / a) - 40 / (40 + a)); m = []; tot = 0.
    while tot < fs * men: q = (3e6**-.9 + rng.random() * (3e8**-.9 - 3e6**-.9))**(-1 / .9); m.append(q); tot += q
    m = np.array(m); N = len(m); rs = 1.05 * np.sqrt(m / 1e8) * comp
    u = np.linspace(0, 40, 2001)[1:]; cu = np.log1p(u / a) - u / (u + a); rr = np.interp(rng.random(N) * cu[-1], cu, u); d = rng.normal(size=(3, N)); sx = d / np.sqrt((d**2).sum(0)) * rr; sv = rng.normal(0, 125., (3, N))
    act = lambda i: np.searchsorted(rel, i, side="right"); k = act(0); A = np.zeros((3, n)); As = J.acc(sx, P) if N else None
    for i in range(nt - 1):
        if N: sv = sv + As * dt / 2; sx = sx + sv * J.K * dt; As = J.acc(sx, P); sv = sv + As * dt / 2
        k2 = act(i); new = slice(k, k2)
        if k2 > k or i == 0: A[:, :k2] = J.acc(X[:, :k2], P)                      # start of new stars
        V[:, :k2] += A[:, :k2] * dt / 2; X[:, :k2] += V[:, :k2] * J.K * dt; Z = J.acc(X[:, :k2], P)
        if N: B = np.zeros((3, k2)); clumps(np.ascontiguousarray(X[:, :k2]), B, sx, m, rs, B); Z = Z + B * KG
        A[:, :k2] = Z; V[:, :k2] += Z * dt / 2; k = k2
    np.savez_compressed(O + "s%04d.npz" % seed, o=np.array(g.obs(np.concatenate([X, V]))).astype("f4"), fs=fs, comp=comp, N=N, rel=rel * dt - T)
if __name__ == "__main__":
    st = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    for s in range(int(sys.argv[1]), int(sys.argv[2]), st):
        if M_ == 2e4 and s >= 80 and s % len(F) not in (2, 3): continue                      # later runs: only 3 and 5 percent in clumps
        if os.path.exists(O + "s%04d.npz" % s): continue
        t = time.time(); make(s); print(s, F[s % len(F)], "%.0f s" % (time.time() - t), flush=True)
    print("DONE")
