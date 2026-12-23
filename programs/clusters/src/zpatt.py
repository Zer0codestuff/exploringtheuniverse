"""Round 5 goal 2: attack on the opened result."""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src"]; import zp as Q, zpnui as N, zpfore as Z0
d = Q.load(); d["r"] = Q.real(d, False); g = d[(d.kind == "G") & (d.nueff < 1.5)].reset_index(drop=True)
print("1. clip limits, extra scatter:"); [print(f"  clip {c} scatter {t}: raw Z {1000*N.solve(g, [], False, c, tau=t)[0][1]:.1f}, corrected {1000*N.solve(g, [], True, c, tau=t)[0][1]:.1f}, ln s {N.solve(g, [], False, c, tau=t)[0][0]:.4f}") for c in (2., 2.5, 3., 4., 5.) for t in (.0, .012, .025)]
p = Q.fit(g, g.r.values, "G", 0.); print("2. mixture likelihood: raw Z %.1f, ln s %.4f, light %.2f" % (1000 * p[1], p[0], p[7]))
h = g[g.dim < .005]; print("3. medians, light < 0.5 percent, no model: r against 1/plx"); 
for a, b in ((.3, .4), (.4, .5), (.5, .6), (.6, .8), (.8, 1), (1, 1.5), (1.5, 2.5), (2.5, 5), (5, 30)):
    x = h[h.parallax.between(a, b)]; y = np.log(x.parallax / (x.parallax - x.zp)); m = x.r.median(); e = 1.2533 * 1.4826 * (x.r - m).abs().median() / len(x) ** .5; c = (x.r + y).median(); pl = np.average(x.parallax); print(f"  plx {a} to {b}: n {len(x):5d} median r {m:+.4f} +- {e:.4f}; as Z with s = 1: {-1000*pl*(np.exp(m)-1):+.1f} +- {1000*pl*e:.1f}; after correction {-1000*pl*(np.exp(c)-1):+.1f}")
print("4. is the parallax tied to the orbit? scatter of r over the error without parallax, by share of the error of a0:"); u = (g.r - np.log1p(.0542 / g.parallax) + g.dim) / g.rel
for a, b in ((0, .2), (.2, .4), (.4, .6), (.6, .8), (.8, 1)): k = ((g.ra / g.rel) > a) & ((g.ra / g.rel) <= b); print(f"  {a} to {b}: n {k.sum()} width {1.4826*(u[k]-u[k].median()).abs().median():.3f}")
al = Z0.derive(Z0.base()); print("5. listed parallax error of these stars %.4f; of other G 9 to 12 orbits without velocities: see below" % g.parallax_error.median())
print("6. short periods by a0 (corrected Z):"); 
for a, b in ((0, .3), (.3, .8), (1.2, 2), (2, 3), (3, 4), (4, 5)):
    for lo, hi in ((0, .3), (.3, .6), (.6, 50)):
        x = g[g.yr.between(a, b) & g.semi_major_axis.between(lo, hi)].reset_index(drop=True)
        if len(x) > 200: c = N.solve(x, [], True)[0]; e = N.err(x, [], True, 20); print(f"  P {a} to {b} a0 {lo} to {hi}: n {len(x)} Z {1000*c[1]:+.1f} +- {1000*e[1]:.1f}, ln s {c[0]:+.4f} +- {e[0]:.4f}")
