"""Attacks on the exclusion of law 1 (duallaws.py): the wide range cut to the separations of the confirmed sample, lens share alternatives, own-sample share, smallest h that saves the law."""
import contextlib, io
with contextlib.redirect_stdout(io.StringIO()): exec(open("programs/lensing/duallaws.py").read().split("if __name__")[0])
def run(lo, hi, h, b, lab):
    w = T[(T.lo >= lo) & (T.hi <= hi)]; ew = sum(X(r) for r in w.itertuples()); ce = np.sqrt((w.comp_err**2 * w.n).sum() / w.n.sum()) / .8
    R = np.maximum(rng.gamma(w.n.sum() + .5, 1, M) - w.stars.sum(), 1e-3) / (ew * err(max(.06, ce if lo < 500 else .06))); mu = R * E * h * b
    print(f"{lab:58s} wide {w.n.sum():2d} doubles, B {b:.2f}, expected {np.median(mu):5.1f}, P(<=3) {poisson.cdf(3, mu).mean():.4f}, P(<=4) {poisson.cdf(4, mu).mean():.4f}")
kp = 8.4
for lo, hi in ((300, 1500), (500, 1500), (300, 900), (500, 900), (500, 1100), (700, 1900)):
    for al in (-1, -1.2): run(lo, hi, rng.beta(d + .5, l + .5, M), B(al, -.55, hi=(lo * kp / 1e3, hi * kp / 1e3)), f"{lo} to {hi} mas, active r^{al}")
b = B(-1, -.55)
for nm, a, c in (("prior flat instead of Jeffreys", d + 1, l + 1), ("the 2 dubious lenses are physical", d + 2.5, l - 1.5), ("4 quads count as lenses", d + .5, l + 4.5), ("2 more physical pairs are lenses", d - 1.5, l + 2.5)): run(300, 1500, rng.beta(a, c, M), b, nm)
for h0 in (.1, .15, .2, .25, .3, .5): run(300, 1500, h0, b, f"h fixed at {h0}")
