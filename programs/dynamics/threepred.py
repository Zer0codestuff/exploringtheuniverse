"""Predicted velocities of the three heavy dark candidates from the joint posteriors (three.py joint), with host mass spread; writes programs/dynamics/rv_<id>.csv"""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]
import joint as J; from tiorb import m2dark
S = {4077255953522605824: (.89, .04), 5219699838168437504: (1.18, .09), 5267151117889973504: (.60, .05)}; g = np.random.default_rng(3); t = np.r_[np.arange(2026.5, 2034.01, .25)]
for s, (m, e_) in S.items():
    h = np.load(f"data/dynamics/vol/three_{s}_2.npy"); h = h[g.integers(len(h), size=1500)]; P, e, ph, w = np.exp(h[:, 0]), h[:, 1], h[:, 2], h[:, 5]; A = h[:, 3] / h[:, 11] / P**(2 / 3); M1 = g.normal(m, e_, 1500); m2 = np.array([m2dark(a, x) for a, x in zip(A, M1)]); f = h[:, 8]; K = J.VK * 2 * np.pi / P * h[:, 3] / h[:, 11] * np.sqrt(1 - h[:, 4]**2) / np.sqrt(1 - e**2)
    x = 2 * np.pi * (t[:, None] - 2017.5) / P + ph; E = x.copy()
    for _ in range(80): E -= np.clip((E - e * np.sin(E) - x) / (1 - e * np.cos(E)), -.7, .7)
    d = 1 - e * np.cos(E); v = h[:, 7] + K * np.sqrt(1 - e**2) * (-np.sin(E) * np.sin(w) + np.sqrt(1 - e**2) * np.cos(E) * np.cos(w)) / d; q = np.percentile(v, [2.5, 16, 50, 84, 97.5], axis=1).T; T = 2017.5 - ph * P / 2 / np.pi; T += np.round((2020 - T) / P) * P
    print(s, "host %.2f +- %.2f: companion %.2f (68%% %.2f-%.2f, 95%% %.2f-%.2f), chance above 1.38: %.2f" % (m, e_, *np.percentile(m2, [50, 16, 84, 2.5, 97.5]), (m2 > 1.38).mean()), "| periastron %.2f (%.2f-%.2f), next %.1f (%.1f-%.1f)" % (*np.percentile(T, [50, 2.5, 97.5]), *np.percentile(T + P, [50, 2.5, 97.5])), "K(dark) %.1f, systemic %.1f" % (np.median(K), np.median(h[:, 7]))); print("   velocity", {round(a, 2): "%.1f (%.1f to %.1f)" % (b[2], b[0], b[4]) for a, b in zip(t[::4], q[::4])}); pd.DataFrame(np.c_[t, q], columns=["year", "p2.5", "p16", "rv_kms", "p84", "p97.5"]).round(2).to_csv(f"programs/dynamics/rv_{s}.csv", index=False)
