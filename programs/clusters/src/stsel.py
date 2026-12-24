"""Round 10: did the selection of the Yuan+ 2025 stars cut a warm stream? Artificial streams with the real DR3 errors, measured with DR4 errors. Cut 1: follow-up stars, each DR3 tangential speed within 30 km/s of the orbit. Cut 2 (worst case, stream finder): kept with probability exp(-dev^2 / 2 (3^2 + error^2))."""
import sys; sys.argv = ["x", "none"]; sys.path.insert(0, "programs/clusters/src"); import numpy as np, stjoint as J
b = J.new().merge(J.Y[["source_id", "label", "pmra_error", "pmdec_error"]].rename(columns={"pmra_error": "a3", "pmdec_error": "d3"}).drop_duplicates("source_id"), left_on="id", right_on="source_id"); k = J.S.K * 18; e3 = k * np.sqrt(b.a3 * b.d3).values; e4 = 1.07 * k * np.sqrt(b.pmra_error * b.pmdec_error).values; old = (b.label == "old").values; rng = np.random.default_rng(0); print("stars", len(b), "stream finder", old.sum(), "median error km/s DR3 %.1f DR4 %.1f" % (np.median(e3), np.median(e4)))
def ml(r, e, g=np.linspace(0, 30, 301)): v = g[:, None]**2 + e**2; return g[np.argmin((r * r / v + np.log(v)).sum(1))]
for s in (1, 2, 4, 6, 8, 12):
    out = {q: [] for q in ("none", "30 km/s", "stream finder, worst case", "as mixed")}; kept = {q: [] for q in out}
    for _ in range(300):
        M = 40; i = np.tile(np.arange(len(b)), M); t = rng.normal(0, s, (2, len(i))); c = np.sqrt(np.maximum(e3[i]**2 - e4[i]**2, 0)); y4 = t + rng.normal(size=t.shape) * e4[i]; y3 = y4 + rng.normal(size=t.shape) * c; box = (np.abs(y3) < 30).all(0); sf = rng.random(len(i)) < np.exp(-.5 * (y3**2).sum(0) / (9 + e3[i]**2)); K = {"none": box | True, "30 km/s": box, "stream finder, worst case": sf, "as mixed": np.where(old[i], sf, box)}
        for q, w in K.items():
            kept[q].append(w.mean()); j = np.concatenate([rng.permutation(np.where(w & (i == h))[0])[:1] for h in range(len(b))]); out[q].append(ml(y4[1, j], e4[i[j]]))
    print("true across %4.0f:" % s, "; ".join("%s: found %.1f (%.1f to %.1f), kept %.2f" % (q, np.median(out[q]), *np.percentile(out[q], [2.5, 97.5]), np.mean(kept[q])) for q in out), flush=True)
