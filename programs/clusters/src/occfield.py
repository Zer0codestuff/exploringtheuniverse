"""Round 11, before the freeze: core of each cluster, size of the tube, field expected in each tail (from other velocities), stars lost by missing speeds. No tail is counted."""
import sys; sys.path.insert(0, "programs/clusters/src"); import occ, numpy as np
d = occ.catalogue(); print("catalogue", len(d), "double", int(d.double.sum()), flush=True)
for n in "Hyades Praesepe ComaBer NGC752 COINGaia13 Alessi9 Ruprecht147 NGC6633 Alessi3 Collinder350 Alessi96 Stock2".split():
    s = occ.Cluster(d, n, tag="c"); core = s.R < 10; dist = np.linalg.norm(s.c - occ.B.SX); o = []
    for MG in (4., 5., 6., 7., 8.):
        k = s.cut(MG); f = s.field(k); o.append("%g: %.1f %.1f (x%.1f)" % (MG, f[1][0], f[-1][0], max(f[1][2], f[-1][2])))
    P = s.T["P"]; R = np.linalg.norm(P[:, :3], axis=1); w = (R > 50) & (R < 200)
    print("%-12s %3.0f pc, core stars %d, v scatter %s, models kept %.2f | field lead trail by M_G: %s" % (n, dist, s.ncore, np.round(s.T["s"], 1), s.T["kept"], "; ".join(o)), flush=True)
