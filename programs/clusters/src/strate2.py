"""Streams, step 5 (after opening): expected pairs corrected with the measured rate of unevolved halo stars, ED-2 selection bias, likelihood ratios."""
import sys; sys.argv = ["x", "expected"]; import numpy as np, pandas as pd, io, contextlib
with contextlib.redirect_stdout(io.StringIO()): exec(open("programs/clusters/src/strate.py").read())
u = (ctl.k.sum() - ctl.b.fillna(0).sum()) / (ctl.e.fillna(ctl.e.mean()).sum() * rf); print("unevolved halo stars against giants: rate factor %.2f" % u)
st["x2"] = st.x * np.where(st.evolved, 1, u)
for g in ("LIGHT", "HEAVY"):
    z = st[st.grp == g]; print(g, "found", z.k.sum(), "expected %.1f, with the dwarf factor %.1f" % (z.x.sum(), z.x2.sum()), "| ED-2 alone %.1f found %d" % (z.x2[z.sid == 900].sum(), z.k[z.sid == 900].sum()), "| without ED-2 %.1f found %d" % (z.x2[z.sid != 900].sum(), z.k[z.sid != 900].sum()))
    for nm, y in (("all", z), ("without ED-2", z[z.sid != 900])):
        x, k = y.x2.sum(), y.k.sum(); c = .06; l1, l0 = poisson.pmf(k, x), poisson.pmf(k, x * (.16 * (1 - c) + c)); print("   ", nm, "P(<=k|field rate) %.3f, P(>=k|globular rate) %.3f, likelihood ratio field/globular %.2f" % (poisson.cdf(k, x), poisson.sf(k - 1, x * (.16 * (1 - c) + c)), l1 / l0))
q = ctl[(ctl.k == 1) & (ctl.D < 2)]; r5 = np.sqrt(q.c5 / q.nt); a0 = ctl[(ctl.k == 0) & (ctl.D < 2)]; print("detected halo dwarfs within 2 kpc: own 5-parameter scatter over the median of single stars above 1.4:", (r5 / np.sqrt(a0.c5 / a0.nt).median() > 1.4).mean().round(2), "of", len(q))
