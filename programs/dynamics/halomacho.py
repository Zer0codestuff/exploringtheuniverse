"""Survival of halo wide binaries among compact perturbers of mass M: Monte Carlo of impulsive encounters.
A fraction f of the dark matter for a time T equals f = 1 for f T, so one run per M gives all f. Output data/dynamics/macho_M.npz: projected separations against a0 and f T."""
import sys, numpy as np
G = 4.30091e-3; MB = 1.2; RHO = 0.0085; V = 300.; T = 1e4    # pc, Msun, km/s; Msun/pc3; km/s; Myr
KM = 1.02271                                                  # pc/Myr per km/s
M = float(sys.argv[1]); N = int(sys.argv[2]) if len(sys.argv) > 2 else 6000
r = np.random.default_rng(int(M)); snaps = np.array([0, .01, .02, .03, .05, .07, .1, .15, .2, .3, .4, .5, .7, 1.0])
def iso(n): u = r.normal(size=(n, 3)); return u / np.linalg.norm(u, axis=1)[:, None]
def place(a, e):                                               # random phase and orientation
    m = r.uniform(0, 2 * np.pi, len(a)); E = m.copy()
    for _ in range(12): E -= (E - e * np.sin(E) - m) / (1 - e * np.cos(E))
    p = iso(len(a)); q = np.cross(p, iso(len(a))); q /= np.linalg.norm(q, axis=1)[:, None]; b = np.sqrt(1 - e * e); nn = np.sqrt(G * MB / a**3)
    x = (a * (np.cos(E) - e))[:, None] * p + (a * b * np.sin(E))[:, None] * q
    v = (nn * a / (1 - e * np.cos(E)))[:, None] * (-np.sin(E)[:, None] * p + (b * np.cos(E))[:, None] * q)
    return x, v
a0 = 10 ** r.uniform(-2.5, .3, N); a = a0.copy(); e = np.sqrt(r.uniform(0, 1, N)) * .995; e0 = e.copy(); alive = np.ones(N, bool)
n = RHO / M; res = np.full((len(snaps), N), np.nan)
def proj(a, e, alive):
    x, _ = place(np.where(alive, a, 1.), np.where(alive, e, 0.)); return np.where(alive, np.hypot(x[:, 0], x[:, 1]), np.nan)
res[0] = proj(a, e, alive)
# impact parameters out to bm: several separations, or the radius of a disrupting tidal kick for heavy perturbers
bm = np.maximum(6 * a0.clip(.05), 3 * np.sqrt(2 * G * M * a0 / V / np.sqrt(G * MB / a0))).clip(.5, 60)
rate = n * np.pi * bm**2 * V * KM                              # per Myr
t = np.zeros(N); k = np.ones(N, int)
step = 0
while alive.any() and step < 400000:
    step += 1; i = np.flatnonzero(alive & (k < len(snaps)))
    if not len(i): break
    t[i] += r.exponential(1 / rate[i])
    while True:
        j = i[(k[i] < len(snaps))]; j = j[t[j] > snaps[k[j].clip(max=len(snaps) - 1)] * T]
        if not len(j): break
        x, _ = place(a[j], e[j]); res[k[j], j] = np.hypot(x[:, 0], x[:, 1]); k[j] += 1
    i = i[k[i] < len(snaps)]
    if not len(i): continue
    x, v = place(a[i], e[i]); u = r.uniform(0, 2 * np.pi, len(i)); b = bm[i] * np.sqrt(r.uniform(0, 1, len(i)))
    w = V * np.sqrt(r.chisquare(3, len(i)) / 3).clip(.2)        # encounter speed; flight along z
    c = np.c_[b * np.cos(u), b * np.sin(u)]; b1, b2 = c + x[:, :2] / 2, c - x[:, :2] / 2
    f1, f2 = (2 * G * M / w)[:, None] * b1 / (b1**2).sum(1)[:, None], (2 * G * M / w)[:, None] * b2 / (b2**2).sum(1)[:, None]
    v[:, :2] += f2 - f1
    R = np.linalg.norm(x, axis=1); En = (v**2).sum(1) / 2 - G * MB / R; bad = (En >= -G * MB / 2 / 3.0)     # beyond a = 3 pc: lost to the Galactic tide
    an = np.where(bad, 1., -G * MB / 2 / np.where(bad, -1, En)); h2 = (np.cross(x, v)**2).sum(1)
    a[i] = an; e[i] = np.sqrt((1 - h2 / (G * MB * an)).clip(0, .9999)); alive[i[bad]] = False
np.savez(f"data/dynamics/macho_{M:g}.npz", a0=a0, e0=e0, res=res, snaps=snaps, step=step)
for lo, hi in ((.03, .06), (.1, .2), (.3, .6), (.6, 1.)):
    q = (a0 > lo) & (a0 < hi); print(f"M={M:g} a0 {lo}-{hi}: surviving fraction at f=", " ".join(f"{s:g}:{np.isfinite(res[m, q]).mean():.2f}" for m, s in enumerate(snaps) if s in (.01, .05, .1, .3, 1.)), flush=True)
