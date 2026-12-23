"""Is there a third point near a Gaia pair? With A, B, attitude and background solved per visit, one constant share of the total light is fitted at every place of a grid. usage: thirdpoint.py <source_id> [inject E N share]"""
import sys; A_ = sys.argv[1:]; sys.path[:0] = [".", "programs/lensing"]; sys.argv = ["x", "none"]; import warnings; warnings.simplefilter("ignore"); import numpy as np, pandas as pd, qsoscene as S, qsoimg as Q
sid = int(A_[0]); d = pd.read_csv("data/lensing/qso/img.csv").drop_duplicates("source_id").set_index("source_id").loc[sid]; rd = Q.read
def solve(inj=None):
    s = S.Scene(sid); q = s.q
    if inj: E, N, c = inj; b = s.c0; u = q.X - (s.S * (b[0] + E) + s.C * (b[1] + N) + s.z)[q.tr][:, None]; q.Y = q.Y + c * q.F[q.tr][:, None] * q.at(q.T, u)
    a, _ = s.fit(d.sep * np.sin(np.radians(d.pa)), d.sep * np.cos(np.radians(d.pa)), d.f); return s, a
def grid(s, a, st=20, R=460):
    q = s.q; W = s.W * s.ok[q.tr][:, None]; sw = np.maximum(W.sum(1)[:, None], 1e-12); cen = lambda v: v - (W * v).sum(1)[:, None] / sw; P = []; G = 0
    for v, F in ((a[:4], s.F[0]), (a[4:8], s.F[1])): u = q.X - s.pos(v)[q.tr][:, None]; P.append(cen(q.at(q.T, u))); G = G - cen(q.at(q.G, u)) * F[q.tr][:, None]
    A = [P[0], P[1], G]; y = cen(q.Y); n = q.nt; M = np.zeros((n, 3, 3)); by = np.zeros((n, 3)); bc = lambda v: np.bincount(q.tr, v.sum(1), n)
    for i in range(3):
        by[:, i] = bc(W * A[i] * y)
        for j in range(3): M[:, i, j] = bc(W * A[i] * A[j])
    M[:, 2, 2] += s.sj ** -2; M += np.eye(3) * 1e-9; iM = np.linalg.inv(M); tot = (s.F[0] + s.F[1])[q.tr][:, None]; cen0 = (a[:2] * .5 + a[4:6] * .5); g = np.arange(-R, R + 1, st); C = np.full((len(g), len(g)), np.nan); Z = C.copy(); rchi = s.rchi
    for i, N in enumerate(g):
        for j, E in enumerate(g):
            if min(np.hypot(E + cen0[0] - a[k], N + cen0[1] - a[k + 1]) for k in (0, 4)) < 60: continue
            t = cen(tot * q.at(q.T, q.X - (s.S * (cen0[0] + E) + s.C * (cen0[1] + N) + s.z)[q.tr][:, None])); bt = np.stack([bc(W * A[k] * t) for k in range(3)], 1); num = bc(W * t * y) - np.einsum("ij,ijk,ik->i", bt, iM, by); den = bc(W * t * t) - np.einsum("ij,ijk,ik->i", bt, iM, bt)
            # robust over visits: clip single visits that pull by more than 5 sigma
            v = num / np.maximum(den, 1e-9); m = np.median(v[den > np.percentile(den, 30)]); r = np.clip((num - m * den) / np.sqrt(np.maximum(den, 1e-9) * rchi), -4, 4) * np.sqrt(np.maximum(den, 1e-9) * rchi); C[i, j] = m + r.sum() / den.sum(); Z[i, j] = C[i, j] * np.sqrt(den.sum() / rchi)
    return g, C, Z
inj = tuple(map(float, A_[2:5])) if len(A_) > 4 else None; s, a = solve(inj); g, C, Z = grid(s, a); E, N = np.meshgrid(g, g); rr = np.hypot(E, N)
for lo, hi in ((60, 150), (150, 250), (250, 350), (350, 460)): k = (rr >= lo) & (rr < hi) & np.isfinite(C); i = np.argmax(np.where(k, C, -9)); print(f"  {lo}-{hi} mas: largest share {C.flat[i]:+.4f} (signal {Z.flat[i]:.1f}) at E {E.flat[i]} N {N.flat[i]}; smallest {C[k].min():+.4f}; rms {C[k].std():.4f}")
