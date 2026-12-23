"""Round 5 goal 2, blinded: why do dwarfs and giants differ? residual of the dwarfs against the giants' relation (secret numbers cancel)."""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src"]; import zp as Q
d = Q.load(); d["r"] = Q.real(d); g = d[d.kind == "G"].reset_index(drop=True); p = Q.fit(g, g.r.values, "G", 0.); D = d[d.kind == "D"].copy(); D["x"] = D.r - (p[0] + np.log1p(-p[1] / D.parallax)); D["Am"] = D.A / D.m1 ** (1 / 3)
def tab(c, b, q): 
    for k, z in q.groupby(pd.cut(q[c], b)): w = z.x; print(f"  {c} {str(k):16s} n {len(w):5d} median {w.median():+.3f} +- {1.25*w.std()/max(len(w),1)**.5:.3f}  16/84 percent {w.quantile(.16):+.3f} {w.quantile(.84):+.3f}  share below -0.15: {(w<-.15).mean():.2f}  mode {(lambda h: (h[1][h[0].argmax()] + h[1][h[0].argmax() + 1]) / 2)(np.histogram(w, np.arange(-.4, .3, .03))):+.3f}")
print("dwarfs minus giants relation"); tab("Am", [.42, .45, .48, .52, .57, .62, .7, .9, 2], D); print("only Am 0.48 to 0.62"); q = D[D.Am.between(.48, .62)]
for c, b in (("parallax", [.3, 1.5, 2.5, 4, 7, 40]), ("MG", [3, 3.5, 4, 4.5, 5, 6, 8]), ("yr", [0, .05, .2, .8, 2, 5]), ("rel", [0, .03, .05, .08])): tab(c, b, q)
x = g.r - (p[0] + np.log1p(-p[1] / g.parallax) - p[7] * g.dim); g["x"] = x; print("giants, residual"); 
for c, b in (("MG", [-5, -2, -1, 0, .5, 1, 1.5, 2, 2.6]), ("A", [.02, .1, .15, .2, .25, .3, .35, .4, .5, .7, 1, 2]), ("dim", [-.001, .002, .005, .01, .02, .04]), ("yr", [0, .3, .8, 2, 3, 4, 5])): tab(c, b, g)
