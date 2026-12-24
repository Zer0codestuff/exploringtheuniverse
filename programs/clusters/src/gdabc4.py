"""summary of gdabc3 (20-degree parts)"""
import json, sys, glob, numpy as np
R = [json.loads(l) for d in sys.argv[1:] for f in glob.glob("data/clusters/r10/abc3_%s_*.jsonl" % d) for l in open(f)]; A = [(r["fs"], *w) for r in R for w in r["w"] if w]; A = np.array(A); fs, V, U, U2, W, n = A.T; print("streams", len(R), "parts", len(A))
for f in np.unique(fs):
    k = fs == f; print("clumps %.2f parts %3d | median V %.2f across %.2f | V>=2.0 %.3f, across<=0.9 %.3f, both %.3f; V>=3.1 and across<=0.9 %.3f; streams kept %d of %d" % (f, k.sum(), np.median(V[k]), np.median(U[k]), np.mean(V[k] >= 2), np.mean(U[k] <= .9), np.mean((V[k] >= 2) & (U[k] <= .9)), np.mean((V[k] >= 3.1) & (U[k] <= .9)), sum(r["fs"] == f and all(r["w"]) for r in R), sum(r["fs"] == f for r in R)))
k = (V > 2) & (V < 4.4); print("parts with V 2.0 to 4.4: %d, across median %.2f (5 to 95%%: %.2f to %.2f), across <= 0.9 in %.2f, <= 0.2 in %.2f" % (k.sum(), np.median(U[k]), *np.percentile(U[k], [5, 95]), np.mean(U[k] <= .9), np.mean(U[k] <= .2)))
