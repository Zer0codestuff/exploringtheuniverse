"""Round 7: backward orbits of stars and clusters in static Galaxy models. kpc, km/s, Myr. State arrays (6, n)."""
import numpy as np
G = 4.30091e-6; K = 1.0227122e-3   # kpc (km/s)^2 / Msun; km/s in kpc/Myr
k = 4.740470464
AG = np.array([[-0.0548755604, -0.8734370902, -0.4838350155], [0.4941094279, -0.4448296300, 0.7469822445], [-0.8676661490, -0.1980763734, 0.4559837762]])
SUN = dict(huang=(8.178, .025, 7.01, 220 + 10.13, 4.95), new=(8.178, .0208, 11.1, 248.5, 7.25), r834=(8.34, .025, 11.1, 234.04 + 12.24, 7.25))
def _hern(M, c): return lambda r: G * M / (r * (r + c)**2)                  # acc / r vector factor
def _nfw(M, a): return lambda r: G * M * (np.log1p(r / a) - r / (r + a)) / r**3
def _plaw(M_a, al, rc):                                                    # MWPotential2014 bulge: density r^-1.8 exp(-(r/1.9)^2), mass M_a total
    from scipy.special import gammainc; s = (3 - al) / 2; return lambda r: G * M_a * gammainc(s, (r / rc)**2) / r**3
def _nfwv(v2, a, r0):                                                      # normalised to v^2 at r0
    f = lambda r: (np.log1p(r / a) - r / (r + a)) / r**3; n = v2 / (f(r0) * r0**2); return lambda r: n * f(r)
MOD = {  # spherical parts, Miyamoto-Nagai disc (M, a, b)
 "gala": ([_hern(5e9, 1.), _hern(1.71e9, .07), _nfw(5.4e11, 15.62)], (6.8e10, 3., .28)),
 "bovy": ([_plaw(.5e10, 1.8, 1.9), _nfw(4.37e11 / 1.0, 16.)], (6.8e10, 3., .28)),
 "heavy": ([_hern(5e9, 1.), _hern(1.71e9, .07), _nfw(8.2e11, 19.)], (6.8e10, 3., .28))}
def acc(x, m):
    S, (M, a, b) = MOD[m]; r = np.sqrt((x**2).sum(0)) + 1e-6; f = sum(s(r) for s in S); zb = np.sqrt(x[2]**2 + b * b); D = (x[0]**2 + x[1]**2 + (a + zb)**2)**1.5
    A = -f * x; A[:2] -= G * M / D * x[:2]; A[2] -= G * M / D * x[2] * (a + zb) / zb; return A * K          # km/s per Myr
def cart(ra, de, d, pmra, pmde, rv, sun="new"):
    R0, z0, U, V, W = SUN[sun]; a, e = np.radians(ra), np.radians(de); o = np.ones(np.broadcast(ra, de, d, pmra, pmde, rv).shape)
    r = np.array([np.cos(e) * np.cos(a) * o, np.cos(e) * np.sin(a) * o, np.sin(e) * o]); p = np.array([-np.sin(a) * o, np.cos(a) * o, 0 * o]); q = np.array([-np.sin(e) * np.cos(a) * o, -np.sin(e) * np.sin(a) * o, np.cos(e) * o])
    X = AG @ (r * d); V3 = AG @ (r * rv + k * d * (p * pmra + q * pmde)); return np.concatenate([X + np.array([-R0, 0, z0])[:, None], V3 + np.array([U, V, W])[:, None]])
def run(s, T, dt, m="gala", keep=1):
    """leapfrog; T < 0 backward. Returns times and states (nt, 6, n)"""
    x, v = s[:3].copy(), s[3:].copy(); n = int(round(abs(T) / dt)); h = np.sign(T) * dt; out = [s.copy()]; A = acc(x, m)
    for i in range(n):
        v = v + A * h / 2; x = x + v * K * h; A = acc(x, m); v = v + A * h / 2
        if (i + 1) % keep == 0: out.append(np.concatenate([x, v]))
    return np.arange(len(out)) * h * keep, np.array(out)
def closest(a, b, t):
    """closest approach between two trajectories (nt,6,n), quadratic between steps by linear relative motion. pc, Myr, km/s"""
    d = a - b; x, v = d[:, :3], d[:, 3:] * K; tau = -(x * v).sum(1) / (v * v).sum(1); h = abs(t[1] - t[0]) / 2; tau = np.clip(tau, -h, h); q = np.sqrt(((x + v * tau[:, None])**2).sum(1)); i = q.argmin(0); j = np.arange(q.shape[1])
    return q[i, j] * 1e3, t[i] + tau[i, j], np.sqrt((d[i, 3:, j]**2).sum(1))
