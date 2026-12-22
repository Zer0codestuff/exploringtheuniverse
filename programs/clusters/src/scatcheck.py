"""Check of scat.py against Hut & Bahcall 1983 / the analytic high-speed ionisation limit sigma_ion = (40/3) pi G m a / v^2 (equal masses) = 8.9 pi a^2 (vc/v)^2."""
import sys, time, numpy as np; sys.path.insert(0, "programs/clusters/src"); import scat as S
r = np.random.default_rng(1); S.safe(.5, .5, .5, 1., 0., 1., 1., r.random(7)); vc = np.sqrt(1.5 * .5)
for x in (.5, 1, 1.5, 2, 4, 8):
    v = x * vc; bm = 4 * np.sqrt(1 + 2 * 1.5 / 4 / (v * v)); N = 1200; t = time.time(); c = np.zeros(5); dE = []
    for i in range(N): o = S.safe(.5, .5, .5, 1., 0., v, bm * np.sqrt(r.random()), r.random(7)); c[o[0]] += 1; dE.append(o[4])
    s = c / N * bm ** 2 * x * x; print("v/vc", x, "bmax %.1f" % bm, "sigma (v/vc)^2 / pi a^2: exchange %.2f +- %.2f, ionisation %.2f +- %.2f, unfinished %.4f" % (s[1] + s[2], bm ** 2 * x * x * np.sqrt(c[1] + c[2]) / N, s[3], bm ** 2 * x * x * np.sqrt(c[3]) / N, c[4] / N), "dE90 %.1e dE99 %.1e" % tuple(np.percentile(dE, [90, 99])), "%.2f ms" % ((time.time() - t) / N * 1e3), flush=True)
