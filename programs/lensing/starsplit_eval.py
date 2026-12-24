"""Star or structure of the quasar? J0111+1713 against controls, blue (below 4700 A), red (above) and calcium triplet, DESI and BOSS"""
import glob, sys, numpy as np, pandas as pd; Q = "data/lensing/qso/star/"; V = np.arange(-600, 601, 25); T = 39628196005544736; j0 = list(V).index(375)
def load(k): return [o for f in sorted(glob.glob(f"{Q}split_{k}_*.pkl")) for o in pd.read_pickle(f)]
def full(o, k): (a, s), (b, t) = o[k, "blue"], o[k, "red"]; w, x = s ** -2, t ** -2; return (a * w + b * x) / (w + x), (w + x) ** -.5
d = load("desi"); t = [x for x in d if x["tid"] == T][0]["o"] if any(x["tid"] == T for x in d) else None; C = [x["o"] for x in d if x["tid"] != T]; print("DESI controls", len(C))
if t is None: import startest3 as S; t = S.split(pd.read_pickle(Q + "desi0.pkl"), 21.37)
for n, g in (("DESI", t),):
    for k in "GK":
        for p in ("blue", "red", "tri", "all"):
            f = (lambda o: full(o, k)) if p == "all" else (lambda o: o[k, p]); b, s = f(g); c = np.array([f(o)[0] for o in C]); e = np.array([f(o)[1] for o in C]); w = np.abs(V - 375) <= 50
            print(f"{n} {k} {p:4s} b(375) = {b[j0]:5.2f} +- {s[j0]:.2f} | controls at 375: median {np.median(c[:, j0]):5.2f}, 16-84% {np.percentile(c[:, j0], 16):5.2f} to {np.percentile(c[:, j0], 84):5.2f}; P(no star gives >= this) {np.mean(c[:, j0] >= b[j0]):.3f}, anywhere {np.mean(c.max(1) >= b.max()):.3f} (max at {V[b.argmax()]}: {b.max():.2f}); P(star of b = 1 gives <= this) {np.mean(c[:, j0] + 1 <= b[j0]):.3f}")
print("weakest exclusion of a star of b = 1 (share of controls + star with b <= J0111) by velocity")
for k in "GK":
    for p in ("red", "all"):
        f = (lambda o: full(o, k)) if p == "all" else (lambda o: o[k, p]); b = f(t)[0]; c = np.array([f(o)[0] for o in C]); P = (c + 1 <= b).mean(0); print(k, p, dict(zip(V[::3].tolist(), P[::3].round(3).tolist())), "max", P.max().round(3), "at", V[P.argmax()])
g = pd.read_pickle(Q + "boss0.pkl"); sys.path[:0] = ["programs/lensing"]; import startest3 as S; o = S.split(g, 21.37)
for k in "GK": print("BOSS", k, {p: (round(o[k, p][0][j0], 2), round(o[k, p][1][j0], 2)) for p in ("blue", "red", "tri")})
B = [x["o"] for x in load("boss")]; print("BOSS controls", len(B)); R = {}
for k in "GK":
    Pd = (np.array([c[k, "red"][0] for c in C]) + 1 <= t[k, "red"][0]).mean(0); cb = np.array([c[k, "red"][0] for c in B]); Pb = (cb + 1 <= o[k, "red"][0]).mean(0); print(k, "scatter of BOSS controls", 1.48 * np.median(np.abs(cb[:, j0])).round(2), "DESI", 1.48 * np.median(np.abs(np.array([c[k, "red"][0][j0] for c in C]))).round(2)); print("   BOSS exclusion", dict(zip(V[::3].tolist(), Pb[::3].round(3).tolist())), "max", Pb.max().round(3), V[Pb.argmax()]); m = np.minimum(Pd, Pb); print("   better of the two, worst velocity", m.max().round(3), V[m.argmax()], "; at 375", Pd[j0].round(4), Pb[j0].round(4))
    a = (full(o, k)[0]); ca = np.array([full(c, k)[0] for c in B]); print("   BOSS all: max", a.max().round(2), "at", V[a.argmax()], "reached by", np.mean(ca.max(1) >= a.max()).round(3))
