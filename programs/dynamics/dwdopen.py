"""Goal F: the look, after the rule of LOG.md. dwdopen.py tag [tag ...]"""
import sys, numpy as np, pandas as pd; sys.path.insert(0, "programs/dynamics"); import dwdrule as R; from dwdfc import sma, D
np.set_printoptions(linewidth=170, precision=2, suppress=True)
def test(n, tags, amin=.1, lab="", pri=((1, 0), (0, 0), (1, 1), (0, 1)), m=20000):
    n = np.asarray(n, float)
    for kq, ke in pri:
        M = R.setup(tags, kq, ke, amin); mu = R.templates(M); a, b, l = R.lam(n[None], mu); l0 = l[0, 0, :, 0]; s = R.S[l0.argmax()]; ok = R.S[2 * (l0.max() - l0) < 1]; C = n.sum() / ((R.mid**s * R.L) @ M).sum(); x, y = R.null(M, mu, C, s, m); no, i, j = np.unravel_index(l[0].argmax(), l[0].shape); e = (C * R.mid**s * R.L) @ M
        print(f"{lab} priors {kq}{ke}: N {n.sum():.0f}, power law C {C:.4f} s {s:+.2f} ({ok.min():+.2f} to {ok.max():+.2f}), expected {e}"); print(f"      best notch {R.NO[no]} depth {R.DG[j]:.2f} slope {R.S[i]:+.2f}, Lambda {a[0]:.1f}, p {(np.sum(x >= a[0]) + 1) / (len(x) + 1):.5f}; fixed 0.8 to 2: Lambda {b[0]:.1f}, p {(np.sum(y >= b[0]) + 1) / (len(y) + 1):.5f}, depth < {R.upper(l)[0]:.2f} (95%); density per factor 10 in the bins {n / np.maximum((R.L * .01) @ M, 1e-9)} %")
def load(tags):
    q = pd.concat([pd.read_parquet(D + f"SEALED_data_{t}.parquet") for t in tags]); q = q[q.z.notna()].copy(); ir = pd.read_parquet(D + "ir.parquet").set_index("source_id"); q["red"] = q.source_id.map(ir.red).fillna(False).astype(bool); q["n_ok"] = q.source_id.map(ir.n_ok); q["bp_rp"] = q.source_id.map(ir.bp_rp); q["MG"] = q.source_id.map(ir.MG); q["a"] = sma(q.P); q["A"] = R.pull(q); q["acc"] = R.accept(q); return q
if __name__ == "__main__":
    T = sys.argv[1:]; q = load(T); H = lambda x: np.histogram(x.a, R.B)[0]; o = q[q.acc]; print("stars", len(q), "accepted", len(o), "red", o.red.sum(), "in 0.1 to 4 AU", o.a.between(.1, 4).sum()); w, r = o[~o.red], o[o.red]; print("bins", R.B, "\nwhite dwarf pairs", H(w), "outside", (w.a < .1).sum(), (w.a > 4).sum(), "\nred", H(r), "outside", (r.a < .1).sum(), (r.a > 4).sum())
    test(H(w), T, lab="MAIN"); test(H(w[w.A > .2]), T, .2, "pull above 0.2", ((1, 0),)); bad = ((w.P - 1).abs() < .1) | ((w.P * 365.25 - 63).abs() < 3); print("near 1 yr or 63 d:", bad.sum()); test(H(w[~bad]), T, lab="without periods near 1 yr", pri=((1, 0),)); o.to_parquet(D + "opened_" + "_".join(T) + ".parquet")
