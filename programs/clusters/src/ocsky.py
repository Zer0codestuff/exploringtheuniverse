"""Round 11, before the freeze: where the model tails lie on the sky, how far, and the magnitude limit that both tails can reach (G < 14.5 for 95 percent of each tail)."""
import sys; sys.path.insert(0, "programs/clusters/src"); import occ, ocnb as B, numpy as np
MS = np.array([[.35, 10.6], [.45, 9.7], [.5, 9.2], [.6, 8.1], [.7, 6.9], [.8, 6.0], [.9, 5.35], [1., 4.75], [1.1, 4.3], [1.2, 3.95], [1.5, 2.8], [2., 1.4], [3., -.1]])
mg = lambda m: np.interp(m, MS[:, 0], MS[:, 1])
NAMES = "Hyades Praesepe ComaBer NGC752 COINGaia13 Alessi9 Ruprecht147 NGC6633 Alessi3 Collinder350 Alessi96 Stock2".split()
def stars(n, law="newton", tag="c"):
    """model stars seen from the Sun, moved to the catalogue place of the cluster: frame coordinates, sky, distance, M_G"""
    c, v = B.cat(n); A = occ.axes(c, v); T = occ.tube(n, law, tag); P = T["P"]; X = P[:, :3] @ A + c; d = X - B.SX; D = np.linalg.norm(d, axis=1); u = d / D[:, None] @ B.AG; return T, P, D, np.degrees(np.arctan2(u[:, 1], u[:, 0])) % 360, np.degrees(np.arcsin(u[:, 2])), mg(P[:, 5 + 1])
if __name__ == "__main__":
    for n in NAMES:
        T, P, D, ra, de, M = stars(n); R = np.linalg.norm(P[:, :3], axis=1); w = (R > 50) & (R < 200); o = []; q = [np.percentile(D[w & (P[:, 1] * s > 0)], [5, 50, 95]) for s in (1, -1)]; far = max(q[0][2], q[1][2]); ML = 14.5 + 5 - 5 * np.log10(far); ns = 4 if 1 else 0
        print("%-12s lead %s trail %s pc, beyond 600 pc %.2f %.2f | M_G limit %.1f, model stars per seed %s" % (n, q[0].round(), q[1].round(), (D[w & (P[:, 1] > 0)] > 600).mean(), (D[w & (P[:, 1] < 0)] > 600).mean(), ML, " ".join("%g:%.0f" % (m, (w & (M < m)).sum() / 4) for m in (4, 5, 6, 7, 8))))
