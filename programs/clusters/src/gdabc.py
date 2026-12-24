"""Round 9b: the model streams through the same fit as the data, with the real stars' errors. gdabc.py dir k n -> data/clusters/r10/abc_<dir>_<k>.jsonl"""
import sys, os, json, glob, numpy as np; A = sys.argv[1:]; sys.argv = sys.argv[:1]; sys.path.insert(0, "programs/clusters/src"); import gdfit as F, gdpred as P
m = F.stars(); D0 = F.data(m); n = len(m); out = "data/clusters/r10/abc_%s_%s.jsonl" % (A[0], A[1]); done = {json.loads(l)["f"] for l in open(out)} if os.path.exists(out) else set()
for f in sorted(glob.glob("data/clusters/r10/%s/s*.npz" % A[0])):
    b = os.path.basename(f); s = int(b[1:5])
    if s % int(A[2]) != int(A[1]) or b in done: continue
    z = np.load(f); r = dict(f=b, fs=float(z["fs"]), comp=float(z["comp"])); p = P.prep(f); rng = np.random.default_rng(s); i = np.where((p["f1"] > -60) & (p["f1"] < 0) & (np.abs(p["r2"]) < 6) & (np.abs(p["v"]) < 30) & (np.abs(p["u"]) < 75) & (np.abs(p["a"]) < 75))[0] if p else []
    r["n"] = len(i)
    if len(i) >= 100:
        j = rng.choice(i, n, replace=len(i) < n); D = dict(D0); D["bin"] = np.zeros(n, int); D["x"] = p["f1"][j] / 30 + 1; bg = rng.random(n) < .1
        for q, k, e in (("p", "r2", 0.), ("v", "v", D0["ev"]), ("a", "a", D0["ea"] / F.FL), ("u", "u", D0["eu"] / F.FA)): y = p[k][j] + e * {"a": F.FL, "u": F.FA}.get(q, 1.) * rng.normal(size=n); y[bg] = rng.uniform(-F.W[q], F.W[q], bg.sum()); D[q] = np.clip(y, -F.W[q], F.W[q])
        S = F.summ(F.run(D, 1, 7000)); r.update({k: [float(x) for x in S[k]] for k in ("thin_V", "thin_across0", "wide_V", "wide_across", "thin_width", "wide_width")}); fw = np.exp(0); 
    print(json.dumps(r), file=open(out, "a"), flush=True)
print("DONE")
