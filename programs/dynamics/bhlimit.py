"""All-sky limit on wide black holes from bhw/allsky.parquet"""
import sys, warnings, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]; warnings.simplefilter("ignore")
import bhallsky as S
p = S.parent(); T, n = S.dpac(); a = pd.read_parquet(S.D + "allsky.parquet"); a = a[a.P0.notna()].copy(); W = p.weight.sum()                    # each injection stands for W / N parents
i, j = np.digitize(a.a, S.AB) - 1, np.digitize(a.j9, S.JB) - 1; a["dp"] = T[i.clip(0, 4), j.clip(0, 4)]; a["ok"] = (a.sel == True) & (a.Amin > 1) & (a.jit < .5) & (a.e < .93) & (a.red < 2); f = pd.read_parquet(S.D + "fit.parquet"); sl = pd.read_parquet(S.D + "sel.parquet"); done = len(f) / len(sl)
f["q"] = (f.n >= 25) & (f.jit < .5) & (f.e < .93) & (f.red < 2); print("fitted", len(f), "of", len(sl), "| quality lost in real stars: n %.2f jit %.2f e %.2f red %.2f" % ((f.n < 25).mean(), (f.jit >= .5).mean(), (f.e >= .93).mean(), (f.red >= 2).mean()), "| in injections:", {k: round(v, 2) for k, v in dict(jit=(a.jit >= .5)[a.sel == True].mean(), e=(a.e >= .93)[a.sel == True].mean(), red=(a.red >= 2)[a.sel == True].mean()).items()}); print("A_min > 1 after quality:", (f.q & (f.Amin > 1)).sum())
real = 1 - ((f.jit >= .5) | (f.red >= 2) | (f.n < 25)).mean(); a["w"] = a.dp * a.ok * done * real; print("parents %.1f million; extra real-star quality factor %.2f" % (W / 1e6, real))
def lim(q, tag): N = W * len(q) / len(a); eff = q.w.mean(); print(f"{tag}: parents {N/1e6:.1f} M, efficiency {eff:.4f}, effective stars {N*eff:.3g}, 95% limit {3/(N*eff):.2g} per star")
lim(a, "all"); [lim(a[a.cls == c], c) for c in ("FGK", "giant", "early", "M")]
for lo, hi in ((5, 10), (10, 20), (20, 40), (40, 70), (70, 100)): q = a[a.P0.between(lo, hi)]; e = q.w.mean(); print(f"P {lo}-{hi}: eff {e:.4f}, limit per star with such a black hole {3/(W*e):.2g}, per dex {3/(W*e)/np.log10(hi/lo):.2g} | FGK only {3/(p.weight[p.cls=='FGK'].sum()*q[q.cls=='FGK'].w.mean()):.2g}")
print(a.groupby(pd.cut(a.M2, [3, 5, 10, 20, 30])).w.mean())
# prediction from the DR4 black holes: N_BH known among these parents at P 100 to 2,000 d, slope k in dN/dlogP
if __name__ == "__main__":
    P = np.geomspace(5, 100, 40); eP = np.array([a[np.abs(np.log(a.P0 / x)) < .25].w.mean() for x in P]); 
    for k in (-.3, 0, .06, .36, .7): h = P ** k; lo, hi = np.log10(100 / 365.25), np.log10(2000 / 365.25); norm = np.trapezoid(10 ** (k * np.linspace(lo, hi, 50)), np.linspace(lo, hi, 50)); print(f"slope {k}: expected detections per known black hole at 100 to 2,000 d (if that search were complete): {np.trapezoid(h * eP, np.log10(P)) / norm:.3f}")
