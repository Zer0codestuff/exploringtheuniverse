"""Can the present cluster remove the missing binaries? Hardness and number of close encounters (inside 2a) in 12 Gyr at each star's present place, and rate against both.
Density: Plummer profile scaled to the tabulated mean density inside the half-mass radius (central density = 4.44 times that); projected radius used as true radius (upper limit on density); mean mass 0.5 Msun."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import compare as C, gctab as gt
c, f = C.load(); t = gt.load().set_index("name"); G = 4.30091e-3
def add(d):
    a = (1.3 * d.Pq ** 2) ** (1 / 3); d["xh"] = 887.1 * .8 * .5 / (2 * a) / (.5 * d.sl ** 2); rho = 10 ** d.cluster.map(t.lrhoh) * 4.44 * (1 + (d.rrh / 1.0) ** 2) ** -2.5
    d["Nenc"] = 2 * np.pi * G * 1.8 * (2 * a / 206265) * (rho / .5) / (np.sqrt(6) * d.sl) * 1.0227 * 12000; return d
D = add(c[c.kind == "data"].assign(Pq=lambda x: x.P)); I = c[c.kind == "inj"]; n = I.groupby("source_id").size(); I = add(I[I.det].assign(Pq=lambda x: x.P)); w = 3 / I.source_id.map(n) * len(D) / D.source_id.isin(n.index).sum(); S = D[D.det]; F0 = C.rate(f); f0 = F0[0] / F0[2]
def tab(k, b):
    for lo, hi in zip(b[:-1], b[1:]): m, q = S[k].between(lo, hi), I[k].between(lo, hi); k1, e = m.sum(), w[q].sum(); print(f"  {k} {lo:g} to {hi:g}: found {k1:3d}, expected at the field rate {f0*e:6.1f}, rate {100*k1/e:.2f} +- {100*np.sqrt(max(k1,1))/e:.2f} %/dex, field/cluster {f0*e/max(k1,1):.1f}")
if __name__ == "__main__":
    print("companion 0.5 Msun assumed for hardness; field rate %.2f %%/dex" % (100 * f0)); tab("xh", [0, 1, 3, 10, 30, 1e4]); tab("Nenc", [0, .003, .03, .3, 3, 1e4])
    m, q = (S.xh > 10) & (S.Nenc < .1), (I.xh > 10) & (I.Nenc < .1); print("hard (x > 10) AND undisturbed (N < 0.1): found", m.sum(), "expected at field rate %.1f" % (f0 * w[q].sum()))
