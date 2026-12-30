"""Round 11, POST HOC, tests 2 and 5 against the empirical null: ln(lead/trail) of each cluster = mean + slope * (distance of leading minus trailing tail, per 100 pc) + free scatter, for the data and for EVEN artificial tails at fake places (own dD of each place). usage: ocslope.py main|mask|volume"""
import sys, json; sys.path[:0] = ["programs/clusters/src", "."]; VV = sys.argv[1]; sys.argv = sys.argv[:1]; import numpy as np, ocsky as S; from scipy.optimize import minimize
O = "data/clusters/r12/"; R = {n: json.load(open(O + "null/%s.json" % n)) for n in S.NAMES}; r = np.linspace(-5, 5, 251); amp = np.geomspace(.05, 600, 250)[:, None, None]; rng = np.random.default_rng(11)
def fit(N, F, C, D, slope=True):
    P = []
    for a, f, c in zip(N, F, C): lam = amp * (np.stack([np.exp(r / 2), np.exp(-r / 2)], 1) * c)[None] + np.maximum(f, .02); P.append((a * np.log(lam) - lam).sum(2).max(0))
    P = np.array(P); D = np.array(D)[:, None]
    def nl(p): t = np.exp(np.clip(p[1], -3, 1.5)); g = P - (r - p[0] - (p[2] * D if slope else 0))**2 / 2 / t**2; m = g.max(1); return -(np.log(np.exp(g - m[:, None]).sum(1)) + m - np.log(t)).sum() + .5 * (p[1] / 3)**2
    k = 3 if slope else 2; st = lambda m, t: np.array([m, t, 0.])[:k]; q = min((minimize(nl, st(m, t), method="Nelder-Mead", options=dict(maxiter=600, xatol=.004, fatol=.002, initial_simplex=np.vstack([st(m, t)] + [st(m, t) + .4 * np.eye(k)[i] for i in range(k)]))) for m, t in ((-.3, -1.5), (.3, -.2), (-.3, -.2))), key=lambda z: z.fun); return q.x
C = [np.array(R[n]["C"]) for n in S.NAMES]; N0, F0 = [np.array([R[n]["real"][VV][q] for n in S.NAMES], float) for q in "NF"]; D0 = [R[n]["dD"] / 100 for n in S.NAMES]; size = np.maximum((N0 - F0).sum(1), 1); a, b = fit(N0, F0, C, D0), fit(N0, F0, C, D0, False); A, Q = [], []
for _ in range(120):
    N, F, D = [], [], []
    for n, s in zip(S.NAMES, size): f = R[n]["fakes"][rng.integers(len(R[n]["fakes"]))]; N.append(np.array(f[VV]["N"]) + rng.poisson(np.array(f["inj"]) / R[n]["tot"] * s)); F.append(f[VV]["F"]); D.append(f["dD"] / 100)
    A.append(fit(N, np.array(F), C, D)); Q.append(fit(N, np.array(F), C, D, False))
A, Q = np.array(A), np.array(Q); p = lambda x, y: (np.abs(x - np.median(x)) >= abs(y)).mean()
print("%-7s DATA mean %.2f scatter %.2f | with slope: mean %.2f scatter %.2f slope %.2f per 100 pc || NULL (even tails at fake places) mean sd %.2f, median scatter %.2f, 95 percent of scatter below %.2f; slope sd %.2f | chance: mean %.3f, scatter %.3f, slope %.3f" % (VV, b[0], np.exp(b[1]), a[0], np.exp(a[1]), a[2], Q[:, 0].std(), np.exp(np.median(Q[:, 1])), np.exp(np.percentile(Q[:, 1], 95)), A[:, 2].std(), p(Q[:, 0], b[0]), (Q[:, 1] >= b[1]).mean(), p(A[:, 2], a[2])))
if VV == "main":
    K = [l.split("|") for l in open(O + "octlists.out") if l.startswith("Kos ")]; x = np.array([float(k[4].split()[1]) for k in K]) / 100; y = np.array([float(k[3].split()[1]) for k in K]); c = np.polyfit(x, y, 1); s = [np.polyfit(x[np.arange(len(x)) != i], y[np.arange(len(x)) != i], 1)[0] for i in range(len(x))]; print("lists of Kos 2024, 11 clusters: slope %.2f per 100 pc (one left out %.2f to %.2f), correlation %.2f; at equal distance ln %.2f; without Alessi 3 slope %.2f" % (c[0], min(s), max(s), np.corrcoef(x, y)[0, 1], c[1], s[[k[0].split()[1] for k in K].index("Alessi3")])); perm = [abs(np.corrcoef(x, rng.permutation(y))[0, 1]) for _ in range(5000)]; print("chance of the correlation %.3f" % np.mean(np.array(perm) >= abs(np.corrcoef(x, y)[0, 1])))
