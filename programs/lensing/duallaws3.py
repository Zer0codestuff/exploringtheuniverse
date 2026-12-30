"""All numbers of the node, from its own tables and laws.py."""
import sys; sys.path.insert(0, "nodes/second-black-hole-does-not-light-up"); import numpy as np, pandas as pd, laws as L
D = L.DATA; w = pd.read_csv(D + "wide_pairs.csv"); q = pd.read_csv(D + "quasars.csv.gz"); s = pd.read_csv(D + "confirmed.csv"); rng = np.random.default_rng(1); E = L.Efficiency(pd.read_csv(D + "injected_pairs.csv"))
v = w[w.still & w.sep.between(.5, 1.9)]; f = 10 ** (-.4 * v.dG); f = (f / (1 + f)).values; eff = L.curve(E, f, np.percentile(q.G, np.arange(5, 100, 10))); n = len(q) + len(w); print("quasars", n, "efficiency", eff[1].mean().round(3), "at 60, 100, 150, 200 mas", np.interp([65, 100, 150, 195], *eff).round(2))
d, l = (s.cls == "dual").sum(), (s.cls == "lens").sum(); h = L.share(d, l, rng); pc = lambda x, p: np.percentile(x, p).round(2)
R = L.Rates(w, n, eff[1].mean(), rng); print("wide", R.n, "stars", round(R.stars, 1), "rate", pc(R.wide, [2.5, 50, 97.5]), "h", pc(h, [2.5, 50, 97.5]), "physical", pc(R.wide * h, [2.5, 50, 97.5]))
for c in (3, 4): B = rng.gamma(c + .5, 1, L.M) / R.tight / (R.wide * h); r = rng.gamma(c + .5, 1, L.M) / R.tight; print("count", c, "tight rate", pc(r, [16, 50, 84]), "95% below", pc(r, 95), "B", pc(B, [16, 50, 84]), "below", pc(B, 95), pc(B, 99))
for nm, (a, k) in L.LAWS.items():
    B = L.law(a, k, rng, eff=eff); mu = R.wide * R.tight * h * B; print(f"{nm:36s} B {B:.2f} ({L.law(a, k, rng):.2f} without the slope of the efficiency) expected {np.median(mu):.1f} ({np.percentile(mu,16):.1f} to {np.percentile(mu,84):.1f}); P3 {L.chance(R,h,B,3):.4f} P4 {L.chance(R,h,B,4):.4f}")
for nm, c in (("ASTRID z 2", L.ASTRID2), ("ASTRID z 3", L.ASTRID3), ("Romulus25", L.ROMULUS)): B = L.histogram(c); mu = R.wide * R.tight * h * B; print(f"{nm:36s} B {B:.2f} expected {np.median(mu):.1f} P4 {L.chance(R,h,B,4):.3f}")
print("attacks (law r^-1, then r^-1.2): P(<=4)")
def both(nm, R, h, **k): print(f"  {nm:60s}", *[f"B {b:.2f} exp {np.median(R.wide*R.tight*h*b):.1f} P4 {L.chance(R,h,b,4):.4f};" for b in (L.law(a, -.55, rng, eff=eff, **k) for a in (-1, -1.2))])
for lo, hi in ((.3, .9), (.5, .9), (.5, 1.5)): both(f"wide range {lo} to {hi}", L.Rates(w, n, eff[1].mean(), rng, lo, hi), h, wide=(lo, hi))
both("eccentricity 0.9", R, h, e=.9); both("largest orbit 100 kpc", R, h, a1=100.); both("smallest orbit 0.5 kpc", R, h, a0=.5)
both("four quads counted as lenses", R, L.share(d, l + 4, rng)); both("two of the six physical pairs are lenses", R, L.share(d - 2, l + 2, rng)); both("nearer half", R, L.share(3, 6, rng))
for x in (.15, .2, .25): both(f"share of physical pairs fixed at {x}", R, x)
