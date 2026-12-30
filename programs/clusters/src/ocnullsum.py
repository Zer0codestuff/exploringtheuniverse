"""Round 11, POST HOC, test 1: the empirical null. Each realisation takes one fake place per cluster (real field stars there, field expected by the same method) and adds an EVEN artificial tail of the observed size, seen with centre errors; then the shared ratio is measured as in the data."""
import sys, json, glob; sys.path[:0] = ["programs/clusters/src", "."]; import numpy as np, ocsky as S, ocopen as Z; from ocinj import ratio
O = "data/clusters/r12/"; R = {n: json.load(open(O + "null/%s.json" % n)) for n in S.NAMES}; rng = np.random.default_rng(3); G = dict(ALL=S.NAMES, CLAIM=Z.CLAIM, INDEPENDENT=[n for n in S.NAMES if n not in Z.CLAIM])
print("fake places, counted against expected (mask): cluster, mean N lead trail, mean F, variance/expected, share of places with |N-F| > 3 sqrt(F+1), median ln((N+1)/(F+1))")
for n in S.NAMES: N, F = [np.array([f["mask"][q] for f in R[n]["fakes"]], float) for q in "NF"]; print("%-13s %5.1f %5.1f | %5.1f %5.1f | %6.2f | %.2f | %+.2f | centre errors %s pc %s km/s" % (n, *N.mean(0), *F.mean(0), ((N - F)**2 / np.maximum(F, 1)).mean(), (np.abs(N - F) > 3 * np.sqrt(F + 1)).mean(), np.median(np.log((N + 1) / (F + 1))), np.round(R[n]["ec"], 1), np.round(R[n]["ev"], 2)))
for v in sys.argv[1:]:
    print("---", v)
    for g, L in G.items():
        N0, F0 = [np.array([R[n]["real"][v][q] for n in L], float) for q in "NF"]; C = np.array([R[n]["C"] for n in L]); size = np.maximum((N0 - F0).sum(1), 1); r, e, _, _ = ratio(N0, F0, C); o = {}
        for how in ("counting only", "real places"):
            q = []
            for _ in range(150):
                N, F = [], []
                for n, s in zip(L, size):
                    f = R[n]["fakes"][rng.integers(len(R[n]["fakes"]))]; i = np.array(f["inj"]); i = i / (R[n]["tot"]) * s; F1 = np.array(f[v]["F"]); N.append((np.array(f[v]["N"]) if how == "real places" else rng.poisson(F1)) + rng.poisson(i)); F.append(F1)
                q.append(ratio(N, F, C)[0])
            q = np.array(q); lo, hi = np.percentile(q, [16, 84]); o[how] = "%s: mean %+.2f, sd %.2f, 68 percent %.2f, 95 percent (%.2f to %.2f), as far from 0 as the data %.3f" % (how, q.mean(), q.std(), (hi - lo) / 2, *np.percentile(q, [2.5, 97.5]), (np.abs(q - q.mean()) >= abs(r)).mean())
        print("%-12s real %d/%d field %.0f/%.0f ln %+.2f +- %.2f | %s" % (g, *N0.sum(0), *F0.sum(0), r, e, " | ".join(o.values())), flush=True)
