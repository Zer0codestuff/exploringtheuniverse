"""Would stars in the lens make the two pair images flicker independently? Inverse ray shooting for a minimum and a saddle of high magnification.
Source plane lengths in Einstein radii of one star. usage: mlpair.py <mu> <kappa_star> <source sigma> <track length> [maps]"""
import sys, numpy as np; from scipy.ndimage import gaussian_filter
def field(sign, mu, ks, rng, L=8., px=.04, nr=2.2e7):
    # isothermal: kappa = gamma = 1/2 -+ d; 1 - 2 kappa = sign / mu
    k = .5 * (1 - sign / mu); g = k; a, b = abs(1 - k - g), 1 - k + g; pad = 6; X, Y = (L / 2 + pad) / a, (L / 2 + pad) / b; f = 1.3; n = rng.poisson(ks / np.pi * 4 * X * f * Y * f * 1.0)
    # stars in a box larger than the ray box, smooth matter k - ks elsewhere (box deflection of the stars is compensated by a uniform negative sheet of the same box)
    BX, BY = X * f, Y * f + 6; n = rng.poisson(ks / np.pi * 4 * BX * BY); z = rng.uniform(-BX, BX, n) + 1j * rng.uniform(-BY, BY, n); return k, g, X, Y, BX, BY, z
def sheet(x, y, A, B):
    """Deflection of a uniform rectangle (half sides A, B) with kappa = 1."""
    F = lambda u, v: .5 * (v * np.log(u * u + v * v + 1e-30) + 2 * u * np.arctan(v / np.where(u == 0, 1e-30, u))); G = lambda u, v: .5 * (u * np.log(u * u + v * v + 1e-30) + 2 * v * np.arctan(u / np.where(v == 0, 1e-30, v)))
    ax = (F(x + A, y + B) - F(x + A, y - B) - F(x - A, y + B) + F(x - A, y - B)) / np.pi; ay = (G(x + A, y + B) - G(x - A, y + B) - G(x + A, y - B) + G(x - A, y - B)) / np.pi; return ax, ay
def shoot(sign, mu, ks, rng, L=8., px=.04, rays=40):
    k, g, X, Y, BX, BY, z = field(sign, mu, ks, rng, L); n = int(L / px); H = np.zeros((n, n)); step = 1.2; nx, ny = int(np.ceil(2 * X / step)), int(np.ceil(2 * Y / step)); N = n * n * rays * ((L + 12) / L) ** 2 / mu * mu / mu     # rays per unit area so that a map pixel gets `rays` x mu / mu on average
    d = px / np.sqrt(rays) * 1.0; m = int(np.ceil(step / d)); u = (np.arange(m) + .5) * step / m - step / 2; ux, uy = np.meshgrid(u, u); w = (ux + 1j * uy).ravel(); T = np.array([w ** j for j in range(1, 13)])
    for i in range(nx):
        for j in range(ny):
            c = -X + (i + .5) * step + 1j * (-Y + (j + .5) * step); dz = c - z; r = np.abs(dz); near = r < 3.2; far = 1 / dz[~near]
            # far stars: Taylor series of the complex deflection sum 1/conj(x - z) about the cell centre
            co = [far.sum()] + [(-1) ** q * (far ** (q + 1)).sum() for q in range(1, 13)]; a = np.conj(co[0] + np.tensordot(co[1:], T, 1)); x = c + w
            for q in z[near]: a = a + 1 / np.conj(x - q + 1e-9)
            s = sheet(x.real, x.imag, BX, BY); a = a - ks * (s[0] + 1j * s[1]); sx = (1 - k - g) * x.real - a.real; sy = (1 - k + g) * x.imag - a.imag; o = (np.abs(sx) < L / 2) & (np.abs(sy) < L / 2)
            if o.any(): H += np.histogram2d(sx[o], sy[o], n, [[-L / 2, L / 2]] * 2)[0]
    return H * (step / m) ** 2 / px ** 2
if __name__ == "__main__":
    mu, ks, ss, tr = map(float, sys.argv[1:5]); nm = int(sys.argv[5]) if len(sys.argv) > 5 else 3; px = .04; P = {1: [], -1: []}; rng = np.random.default_rng(5); yrs = np.linspace(0, 1, 24)
    for sign in (1, -1):
        for _ in range(nm):
            H = shoot(sign, mu, ks, rng); print("sign", sign, "mean magnification %.1f of %.1f" % (H[20:-20, 20:-20].mean(), mu), flush=True); H = gaussian_filter(H, ss / px); n = len(H); M = -2.5 * np.log10(H / mu)
            for _ in range(4000):
                x, y, t = *rng.uniform(15, n - 15, 2), rng.uniform(0, 2 * np.pi); X, Y = x + np.cos(t) * tr / px * yrs, y + np.sin(t) * tr / px * yrs
                if min(X.min(), Y.min()) < 2 or max(X.max(), Y.max()) > n - 3: continue
                P[sign].append(M[X.astype(int), Y.astype(int)])
    A, B = np.array(P[1]), np.array(P[-1]); i, j = rng.integers(len(A), size=40000), rng.integers(len(B), size=40000); D = A[i] - B[j]; rm, md = D.std(1), np.abs(D.mean(1))
    print(f"mu {mu} kappa* {ks} source sigma {ss} R_E track {tr} R_E: scatter of the steady offset {D.mean(1).std():.2f} mag; median rms along the track {np.median(rm):.3f}; P(rms < 0.05) {np.mean(rm < .05):.3f}; P(|offset| < 0.09) {np.mean(md < .09):.3f}; P(both) {np.mean((rm < .05) & (md < .09)):.4f}")
