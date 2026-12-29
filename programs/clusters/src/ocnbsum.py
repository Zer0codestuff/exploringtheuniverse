"""Round 11: ratio leading/trailing in the N-body models, by distance and mass"""
import sys, glob, os, numpy as np; sys.path.insert(0, "programs/clusters/src")
def rel(f):
    z = np.load(f); c, vc = z["c"], z["vc"]; d = z["x"] - c; e = np.array([-vc[1] * 0 + vc[0], vc[1], 0]); e /= np.linalg.norm(e); r = np.array([c[0], c[1], 0]) / np.hypot(*c[:2]); up = np.array([0, 0, 1.]); y = np.cross(r, up); y *= np.sign(y @ e); return np.stack([d @ r, d @ y, d @ up], 1), np.stack([(z["v"] - vc) @ r, (z["v"] - vc) @ y, (z["v"] - vc) @ up], 1) / 1.0227122, z["m"], d @ e
if __name__ == "__main__":
    for f in sorted(glob.glob("data/clusters/r12/nb/*.npz")):
        x, v, m, s = rel(f); R = np.linalg.norm(x, axis=1); o = []
        for a, b in ((10, 50), (50, 100), (100, 200), (50, 200), (200, 400), (10, 5000)):
            for lo in (0, .5): k = (R > a) & (R < b) & (m > lo); o.append("%d/%d" % ((k & (s > 0)).sum(), (k & (s < 0)).sum()))
        print("%-22s bound %5.0f Msun |" % (os.path.basename(f)[:-4], m[R < 10].sum()), " ".join(o))
