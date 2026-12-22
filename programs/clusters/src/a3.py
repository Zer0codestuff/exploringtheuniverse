"""Kill test A3: evolutionary state. Dereddened boxes; efficiency corrected rates of field (all and retrograde) and clusters."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import compare as C
c, f = C.load(); p = pd.read_parquet("data/clusters/props.parquet").drop_duplicates("source_id").set_index("source_id")[["MG0", "c0", "Rs", "ebv", "feh"]]; k = pd.read_parquet("data/clusters/field_kin.parquet"); c, f = c.join(p, on="source_id"), f.join(p, on="source_id").join(k[["vphi"]], on="source_id"); r = f[f.vphi < 0]
def line(n, m):
    y = C.rate(c[m(c)]); print(n)
    for nm, d in (("all", f), ("retro", r)):
        x = C.rate(d[m(d)]); C.show("   field " + nm, x); print("      ratio %.2f (%.2f to %.2f)" % C.ratio(x, y) if y[0] else "      ratio > %.2f (95%%)" % C.ratio(x, y)[1])
    C.show("   clusters", y)
for a, b in ((-4, -1.5), (-1.5, -.5), (-.5, .2), (.2, .7), (.7, 1.1), (1.1, 1.6), (1.6, 3)): line(f"M_G0 {a} to {b}", lambda d: d.MG0.between(a, b))
line("RGB below the horizontal branch: M_G0 1.1 to 3, (BP-RP)0 > 0.9", lambda d: d.MG0.between(1.1, 3) & (d.c0 > .9)); line("same, R < 7 Rsun", lambda d: d.MG0.between(1.1, 3) & (d.c0 > .9) & (d.Rs < 7)); line("clump and HB region", lambda d: d.MG0.between(.1, .7) & (d.c0 < 1.15)); line("RGB redward at clump level and above: c0 > 1.2", lambda d: (d.c0 > 1.2) & (d.MG0 < .7))
b = lambda d: d.MG0.between(1.1, 3) & (d.c0 > .9); print("radius of the box: field %s cluster %s" % tuple(np.round(d[b(d) & (d.kind == "data")].Rs.quantile([.05, .5, .95]).values, 1) for d in (f, c)))
