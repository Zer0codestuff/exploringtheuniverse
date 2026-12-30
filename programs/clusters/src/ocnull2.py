"""Round 11, after the page: a tail with a TRUE ratio of 1, 1.5 or 2 of the observed size at fake places; how often is the shared ratio of a group measured as low as the real one? Same draws as ocnullsum.py."""
import sys, json; sys.path[:0] = ["programs/clusters/src", "."]; import numpy as np, ocsky as S, ocopen as Z; from ocinj import ratio
O = "data/clusters/r12/"; R = {n: json.load(open(O + "null/%s.json" % n)) for n in S.NAMES}; G = dict(ALL=S.NAMES, CLAIM=Z.CLAIM, INDEPENDENT=[n for n in S.NAMES if n not in Z.CLAIM]); ND = int(sys.argv[1])
for v in sys.argv[2:]:
    for g, L in G.items():
        N0, F0 = [np.array([R[n]["real"][v][q] for n in L], float) for q in "NF"]; C = np.array([R[n]["C"] for n in L]); size = np.maximum((N0 - F0).sum(1), 1); r, e, _, _ = ratio(N0, F0, C); o = []
        for true in (1, 1.5, 2):
            rng = np.random.default_rng(5); q = []; h = np.array([true, 1.])
            for _ in range(ND):
                N, F = [], []
                for n, s in zip(L, size): f = R[n]["fakes"][rng.integers(len(R[n]["fakes"]))]; i = np.array(f["inj"], float) * h; i *= s * np.sum(f["inj"]) / R[n]["tot"] / max(i.sum(), 1e-9); F1 = np.array(f[v]["F"]); N.append(np.array(f[v]["N"]) + rng.poisson(i)); F.append(F1)
                q.append(ratio(N, F, C)[0])
            q = np.array(q); k = (q <= r).sum(); o.append("true %.1f: median %+.2f sd %.2f, as low as measured %d of %d = %.3f" % (true, np.median(q), q.std(), k, ND, k / ND))
        print("%-5s %-12s measured ln %+.2f | %s" % (v, g, r, " | ".join(o)), flush=True)
