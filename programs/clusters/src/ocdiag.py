"""Round 11, POST HOC (after opening): is a tail that looks empty only displaced? Excess of stars over the field in each tail of one cluster, for offsets of the tube in velocity (outward, along, up) and in place. usage: ocdiag.py NAME..."""
import sys; sys.path[:0] = ["programs/clusters/src", "."]; import occ, ocopen as O, numpy as np
d = occ.catalogue(); g = np.arange(-4, 4.01, 1.)
for n in sys.argv[1:]:
    s = occ.Cluster(d, n, tag="c"); k = s.cut(O.ML[n], erv=8.) & (s.d.G.values < 15.5); Q = np.array([(a, b, c) for a in g for b in g for c in g]); print(n, "scatter of the model tails", s.T["s"].round(2), flush=True)
    for sd, nm in ((1, "lead"), (-1, "trail")):
        j = k & (s.side == sd); D, iC = s.D[j], s.iC[j]; m = np.array([(np.einsum("ij,ijk,ik->i", D - q, iC, D - q) < 11.34).sum() for q in Q]); f = s.field(k)[sd][0]; i = np.argsort(-m)[:3]; print("   %-5s field %.1f, at zero offset %d, best %s" % (nm, f, m[(Q == 0).all(1)][0], "; ".join("%d at (%.0f %.0f %.0f)" % (m[a], *Q[a]) for a in i)))
        w = np.abs(D).max(1) < 6                                             # place offsets: tube wider in space
    for sp in (9.21, 18., 36.):
        kk = s.cut(O.ML[n], erv=8., sp=sp) & (s.d.G.values < 15.5); f = s.field(kk); v = s.vel(); print("   spatial limit %g: lead %d (field %.1f) trail %d (field %.1f); velocity limit 25: lead %d trail %d" % (sp, (kk & (v < 11.34) & (s.side > 0)).sum(), f[1][0], (kk & (v < 11.34) & (s.side < 0)).sum(), f[-1][0], (kk & (v < 25) & (s.side > 0)).sum(), (kk & (v < 25) & (s.side < 0)).sum()), flush=True)
