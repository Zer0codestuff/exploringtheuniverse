"""Goal L (dead against living stars), step a: how far does a white dwarf move to one side of its partner if it falls differently by a fraction D?
Orbit-averaged life of each pair (tide of the Galaxy, force that turns once per Galactic year, passing stars, mass loss at the birth of the white dwarf), then a direct integration of the last orbits.
Every pair runs twice, with +D and -D and the same random numbers. Units: pc, km/s, solar masses. usage: fall_sim.py [case]"""
import numpy as np, sys, time
G, TU, AU = 4.30091e-3, .97779, 206264.8; GG = 233.**2 / 8200; OM = 233. / 8200      # time unit in Myr; force of the Galaxy per mass; angular speed
cr = lambda a, b: np.stack([a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]])
def rot(t): c, s = np.cos(OM * t), np.sin(OM * t); return np.stack([c, s, 0 * c]), np.stack([-s, c, 0 * c])      # direction to the centre and along the rotation, at time t
def tensor(t, nu2):
    g, u = rot(t); return lambda y: -OM**2 * g * (g * y).sum(0) + OM**2 * u * (u * y).sum(0) + nu2 * np.stack([0 * y[2], 0 * y[2], y[2]])
def rhs(j, e, a, M, t, nu2, D):
    L = np.sqrt(G * M * a); T = tensor(t, nu2); hj = -a**2 / 2 * T(j); he = a**2 / 2 * (-nu2 * e + 5 * T(e)) + 1.5 * a * D * GG * rot(t)[0]; return -(cr(j, hj) + cr(e, he)) / L, -(cr(j, he) + cr(e, hj)) / L
def secular(j, e, a, M, t, h, nu2, D):
    k1 = rhs(j, e, a, M, t, nu2, D); k2 = rhs(j + h / 2 * k1[0], e + h / 2 * k1[1], a, M, t + h / 2, nu2, D); k3 = rhs(j + h / 2 * k2[0], e + h / 2 * k2[1], a, M, t + h / 2, nu2, D); k4 = rhs(j + h * k3[0], e + h * k3[1], a, M, t + h, nu2, D)
    j, e = (y + h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) for i, y in enumerate((j, e))); e = e - j * (e * j).sum(0) / np.maximum((j * j).sum(0), 1e-12); n = np.sqrt((j * j).sum(0) + (e * e).sum(0)); return j / n, e / n
def state(j, e, a, M, m):
    en = np.sqrt((e * e).sum(0)); jn = np.sqrt((j * j).sum(0)); P = e / np.maximum(en, 1e-9); Q = cr(j / np.maximum(jn, 1e-9), P); E = m + en * np.sin(m)
    for _ in range(12): E = E - (E - en * np.sin(E) - m) / (1 - en * np.cos(E))
    x = a * ((np.cos(E) - en) * P + jn * np.sin(E) * Q); v = np.sqrt(G * M / a) / (1 - en * np.cos(E)) * (-np.sin(E) * P + jn * np.cos(E) * Q); return x, v
def elements(x, v, M):
    r = np.sqrt((x * x).sum(0)); a = 1 / (2 / r - (v * v).sum(0) / (G * M)); ok = (a > 0) & (a < 1.5); a = np.where(ok, a, 1.); l = cr(x, v); return l / np.sqrt(G * M * a), cr(v, l) / (G * M) - x / r, a, ok
def iso(n, g): x = g.normal(size=(3, n)); return x / np.sqrt((x * x).sum(0))
BINS = np.array([3e3, 5e3, 1e4, 2e4, 5e4]) / AU
def last(j, e, a, M, m, t0, nu2, D, los, orbits=12, ramp=6):
    """direct integration of the last orbits with the force switched on; returns positions at random times"""
    x, v = state(j, e, a, M, m); w = np.sqrt(a**3 / (G * M)); X, V, t = x / a, v * w / a, np.zeros(len(a)); f = D * GG * a**2 / (G * M); tide = w**2; out = np.zeros((3, len(a))); W = np.zeros(len(a)); S = np.zeros(len(a)); T = 2 * np.pi * orbits; R = 2 * np.pi * ramp; gd = rot(t0)[0]; gp = gd - los * (los * gd).sum(0); PB = np.zeros((4, 2, len(a)))      # time in each bin of projected separation, and the cosine on the sky towards the centre (times the sine of the viewing angle)
    def acc(X, t): r = np.sqrt((X * X).sum(0)); return -X / r**3 + f * gd * np.clip(t / R, 0, 1)
    while (t < T).any():
        r = np.sqrt((X * X).sum(0)); h = np.where(t < T, np.minimum(np.minimum(.07 * r, .12 * r**1.5), T - t + 1e-9), 0); k1x, k1v = V, acc(X, t); k2x, k2v = V + h / 2 * k1v, acc(X + h / 2 * k1x, t + h / 2); k3x, k3v = V + h / 2 * k2v, acc(X + h / 2 * k2x, t + h / 2); k4x, k4v = V + h * k3v, acc(X + h * k3x, t + h)
        on = np.where(t >= R, h, 0); out += on * X; S += on * (X * gd).sum(0) / r; W += on; sk = X - los * (los * X).sum(0); sp = np.sqrt((sk * sk).sum(0)); cs = (sk * gp).sum(0) / sp; b = np.digitize(sp * a, BINS) - 1
        for i in range(4): y = on * (b == i); PB[i, 0] += y; PB[i, 1] += y * cs
        X = X + h / 6 * (k1x + 2 * k2x + 2 * k3x + k4x); V = V + h / 6 * (k1v + 2 * k2v + 2 * k3v + k4v); t = t + h
    return out / np.maximum(W, 1e-9) * a, S / np.maximum(W, 1e-9), PB / np.maximum(W, 1e-9)
def run(case, n=15000, seed=1):
    o = dict(alpha=1.2, rho=.08, enc=1., life=True, D=.003, f0=.003, ages=(.3, 6.), secular=True); o.update(case); g = np.random.default_rng(seed); nu2 = 4 * np.pi * G * o["rho"]
    a = 10**g.uniform(*o.get('la', (3.3, 5.1)), n) / AU; en = g.random(n)**(1 / (1 + o["alpha"])) * .98; p = iso(n, g); l = cr(p, iso(n, g)); l /= np.sqrt((l * l).sum(0)); m2 = g.uniform(.15, .9, n); mi = (1.05**-1.35 + g.random(n) * (6**-1.35 - 1.05**-1.35))**(-1 / 1.35); mf = np.clip(.109 * mi + .394, .5, 1.1); M0, M1 = mi + m2, mf + m2; DD = np.minimum(o['D'], o['f0'] / (GG * a**2 / (G * M1))); t1 = np.minimum(1e4 * mi**-2.9, 9000.); t2 = g.uniform(o["ages"][0], o["ages"][1], n) * 1e3; ph0 = g.uniform(0, 2 * np.pi / OM, n)
    st = [[l * np.sqrt(1 - en**2), p * en, a.copy(), np.ones(n, bool)] for _ in range(2)]; sg = (1, -1)
    if o["secular"]:
        H = 40.; tot = t1 + t2 if o["life"] else t2; K = int(np.ceil(tot.max() / H)); H_ = tot / K; born = np.zeros(n, bool) if o["life"] else np.ones(n, bool); sub = 4
        for k in range(K):
            t = k * H_ + ph0; now = (k * H_ >= t1) & ~born; mm = g.uniform(0, 2 * np.pi, n); kick = g.normal(size=(3, n))
            if now.any():      # mass loss: slow against short orbits, sudden for long ones
                for s in st:
                    x, v = state(s[0], s[1], s[2], M0, mm); J, E, A, ok = elements(x, v, M1); P = 2 * np.pi * np.sqrt(s[2]**3 / (G * M0)) * TU; sud = now & (P > .5); s[0], s[1], s[2] = np.where(sud, J, s[0]), np.where(sud, E, s[1]), np.where(sud, A, np.where(now, s[2] * M0 / M1, s[2])); s[3] &= ok | ~sud
                born = born | now
            M = np.where(born, M1, M0); q = np.sqrt(8 * np.pi * G**2 * .03 / 55 * 11.3 * o["enc"] * H_ / TU / 3)      # passing stars: rms change of the relative speed per axis
            for s, d in zip(st, sg):
                J, E = s[0], s[1]
                for i in range(sub): J, E = secular(J, E, s[2], M, t / TU + i * H_ / sub / TU, H_ / sub / TU, nu2, d * DD * born)
                if o["enc"]: x, v = state(J, E, s[2], M, mm); J, E, A, ok = elements(x, v + q * kick, M); s[2] = np.where(ok, A, s[2]); s[3] &= ok
                s[0], s[1] = J, E
        t = (K * H_ + ph0) / TU
    else: t = ph0 / TU
    if o.get('slow_only'):      # time mean of the direction in a Kepler orbit is exactly -e
        ok = st[0][3] & st[1][3]; gd = rot(t)[0]; return a, (st[0][2] + st[1][2]) / 2, -((st[0][1] - st[1][1]) * gd).sum(0) / 2 / DD, -((st[0][1] - st[1][1]) * rot(t)[1]).sum(0) / 2 / DD, ok, M1
    mm = g.uniform(0, 2 * np.pi, n); ok = st[0][3] & st[1][3]; ok &= (st[0][2] < .8) & (st[1][2] < .8); los = iso(ok.sum(), g); R = [last(*(y[..., ok] for y in s[:3]), M1[ok], mm[ok], t[ok], nu2, d * DD[ok], los) for s, d in zip(st, sg)]; gd = rot(t[ok])[0]; a = (st[0][2][ok] + st[1][2][ok]) / 2; q = ((R[0][0] - R[1][0]) * gd).sum(0) / 2 / (DD[ok] * GG * a**2 / (G * M1[ok])) / a; c = (R[0][1] - R[1][1]) / 2 / DD[ok]; se = ((st[0][1] - st[1][1])[:, ok] * gd).sum(0) / 2 * -1.5 / (DD[ok] * GG * a**2 / (G * M1[ok]))
    return a * AU, q, c, se, ok.mean(), np.sqrt((st[0][1][:, ok]**2).sum(0)), M1[ok], (R[0][2][:, 0] + R[1][2][:, 0]) / 2, (R[0][2][:, 1] - R[1][2][:, 1]) / 2 / DD[ok]
CASES = dict(isolated=dict(secular=False, alpha=1., D=1e9, f0=.008), isolated12=dict(secular=False, alpha=1.2, D=1e9, f0=.008), true1=dict(D=.001, f0=1e9), true3=dict(D=.003, f0=1e9), tide=dict(enc=0., life=False, alpha=1.), tide_superthermal=dict(enc=0., life=False), full=dict(), dense=dict(rho=.11), quiet=dict(enc=.5, rho=.05), alpha1=dict(alpha=1.))
def slow(D, seed, **k):
    a0, a, c, s, ok, M = run(dict(D=D, f0=1e9, slow_only=True, la=(3.7, 4.8), **k), n=12000, seed=seed); np.savez(f"data/dynamics/fall/slow_{k.get('tag', 'full')}_{D}_{seed}.npz", a=a, c=c, s=s, ok=ok, M=M)
if __name__ == "__main__":
    for nm in sys.argv[1:]:
        t0 = time.time(); a, q, c, se, ok, e, M, tb, cb = run(CASES[nm]); np.savez(f"data/dynamics/fall/{nm}.npz", a=a, q=q, c=c, se=se, e=e, M=M, tb=tb, cb=cb); print(f"\n{nm}: {CASES[nm]}  kept {ok:.2f}  ({time.time() - t0:.0f} s)")
        for lo, hi in ((2e3, 5e3), (5e3, 1e4), (1e4, 2e4), (2e4, 4e4), (4e4, 1e5)):
            k = (a > lo) & (a < hi); n = k.sum(); tr = np.sort(q[k])[int(.01 * n):int(.99 * n)]; print(f"  a {lo:.0f} to {hi:.0f}: n {n}, shift [D g a^3/GM] mean {q[k].mean():.2f} +- {q[k].std() / n**.5:.2f}, median {np.median(q[k]):.2f}, middle 98% {tr.mean():.2f} | of it slow part {se[k].mean():+.2f} +- {se[k].std() / n**.5:.2f} | mean cosine per unit D {c[k].mean():.2f} +- {c[k].std() / n**.5:.2f}", flush=True)
        w = a**-.6; g_ = np.random.default_rng(2)      # semi-major axes fall as a^-1.6
        for i in range(4):
            f = lambda j: (w[j] * cb[i][j]).sum() / (w[j] * tb[i][j]).sum() / (2 / 3); bs = [f(g_.integers(0, len(a), len(a))) for _ in range(100)]; print(f"  SEEN {BINS[i] * AU:.0f} to {BINS[i + 1] * AU:.0f} au on the sky: mean cosine per unit D {f(np.arange(len(a))):.2f} +- {np.std(bs):.2f}", flush=True)
