"""Round 9b: the model streams in 20 degree parts through the same fit as the data, with the real stars' errors. gdabc3.py dir k n -> data/clusters/r10/abc_<dir>_<k>.jsonl"""
import sys, os, json, glob, numpy as np; A = sys.argv[1:]; sys.argv = sys.argv[:1]; sys.path.insert(0, "programs/clusters/src"); import gdfit as F, gdpred as P
m = F.stars(); D0 = F.data(m); n = len(m); out = "data/clusters/r10/abc3_%s_%s.jsonl" % (A[0], A[1]); done = {json.loads(l)["f"] for l in open(out)} if os.path.exists(out) else set()
WIN = ((-60, -40), (-40, -20), (-20, 0)); K = [m.phi1.between(a, b).values for a, b in WIN]
for f in sorted(glob.glob("data/clusters/r10/%s/s*.npz" % A[0])):
    b = os.path.basename(f); s = int(b[1:5])
    if s % int(A[2]) != int(A[1]) or b in done: continue
    z = np.load(f); r = dict(f=b, fs=float(z["fs"]), comp=float(z["comp"]), w=[]); p = P.prep(f); rng = np.random.default_rng(s + 7)
    for w, ((lo, hi), k) in enumerate(zip(WIN, K)):
        i = np.where((p["f1"] > lo) & (p["f1"] < hi) & (np.abs(p["r2"]) < 6) & (np.abs(p["v"]) < 30) & (np.abs(p["u"]) < 75) & (np.abs(p["a"]) < 75))[0] if p else []; nk = k.sum()
        if len(i) < 40: r["w"].append(None); continue
        j = rng.choice(i, nk, replace=len(i) < nk); D = {q: (v[k] if isinstance(v, np.ndarray) else v) for q, v in D0.items()}; D["bin"] = np.zeros(nk, int); D["x"] = p["f1"][j] / 30 + 1; bg = rng.random(nk) < .1
        for q, c, e in (("p", "r2", 0.), ("v", "v", D["ev"]), ("a", "a", D["ea"]), ("u", "u", D["eu"])): y = p[c][j] + e * rng.normal(size=nk); y[bg] = rng.uniform(-F.W[q], F.W[q], bg.sum()); D[q] = np.clip(y, -F.W[q], F.W[q])
        S = F.summ(F.run(D, 1, 6000)); r["w"].append([S["thin_V"][0], S["thin_across0"][0], S["thin_across0"][4], S["thin_width"][0], len(i)])
    print(json.dumps(r, default=float), file=open(out, "a"), flush=True)
print("DONE")
