"""Round 6: limit from simulations, mixture of clusters with and without dark mass, single clusters. ocbhlim.py"""
import sys, json, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src"]; import ocbhfield as B, ocbhrun as U, ocbhcal as Cc, ocbhfit as E, ocbhconst as K
def per(t, o, fg):
    """log likelihood of every cluster (mass marginalised) at each f, with the shares fitted at that f"""
    gi = U.gid(t); st = np.r_[0, np.flatnonzero(np.diff(gi)) + 1]; kk = np.digitize(t.R, E.RB) - 1; P = U.parts(t, fg); L = []
    for i in range(len(fg)): b, h = o[0][1], o[0][2]; W = P[i][:, :, 0] * (1 - b[kk]) + (P[i][:, :, 1:] @ h) * b[kk]; C = np.add.reduceat(np.log(W + 1e-30), st, axis=1); m = C.max(0); L.append(m + np.log(np.exp(C - m).mean(0)))
    return np.array(L)
def mix(L, i):
    x = np.linspace(0, 1, 401); d = L[i] - L[0]; l = np.array([np.logaddexp(np.log(1 - y + 1e-12), np.log(y + 1e-12) + d).sum() for y in x]); return x[l.argmax()], l.max() - l[0], x[l > l.max() - 1.92].max()
if __name__ == "__main__":
    s = K.data(); o, l = B.go(s); b, h = o[0][1], o[0][2].astype(float); q = np.exp(np.log(E.MQ) @ o[0][3]); g = Cc.segs(s)["numbers"]; J = dict(data=l.tolist()); ix = [0, 4, 5, 6]; fg = B.FG[ix]; L = per(s, o, fg)
    for i in (1, 2, 3): print("mixture, share of clusters with f = %.2f: best %.3f gain %.1f upper %.3f" % (fg[i], *mix(L, i)), flush=True)
    J["mix"] = [mix(L, i) for i in (1, 2, 3)]; c = pd.read_parquet(U.O + "clu.parquet").set_index("ID"); ids = s.ID.drop_duplicates().values; nm = c.name.reindex(ids).values; d = L - L[0]; w = np.argsort(-d[2])[:6]; print("highest single clusters, lnL(0.07) - lnL(0):", [(nm[j], round(d[2][j], 1)) for j in w], "simulated highest:", end=" ")
    x = K.mean0(U.fake(s, 0., b, h, q, 77, seg=g)); oo, _ = B.go(x); dd = per(x, oo, fg); print(np.sort((dd - dd[0])[2])[-6:].round(1), flush=True)
    for n in ("NGC_2516", "NGC_3532", "NGC_6475", "NGC_2632", "Melotte_22", "NGC_2682", "NGC_752"):
        if n in list(nm): j = list(nm).index(n); print(n, "stars", (s.ID == ids[j]).sum(), "inside 0.25:", ((s.ID == ids[j]) & (s.R < .25)).sum(), "lnL - lnL(0) at f", fg[1:], d[1:, j].round(1))
        else: print(n, "not in the sample")
    for f in (.01, .02, .03):
        r = []
        for k in range(12): x = K.mean0(U.fake(s, f, b, h, q, 3000 + k, seg=g)); oo, ll = B.go(x); r.append((ll[3] - ll[0], *B.top(ll)[:2], *mix(per(x, oo, fg), 2)[:2]))
        r = np.array(r); J[f"f{f}"] = r.tolist(); print(f"true f {f}, number profile: lnL(0.02) - lnL(0) = {np.sort(r[:, 0]).round(1)} (data {l[3]-l[0]:.1f}), fitted {r[:, 1].mean():.3f}", flush=True)
    for x0, f in ((.1, .07), (.2, .07), (.3, .05)):
        r = []
        for k in range(6): gg = np.random.default_rng(k); u = gg.random(len(ids)) < x0; a, bb = U.fake(s, 0., b, h, q, 4000 + k, seg=g), U.fake(s, f, b, h, q, 5000 + k, seg=g); u = u[U.gid(s)]; a.loc[u, ["vb", "vp"]] = bb.loc[u, ["vb", "vp"]]; a = K.mean0(a); oo, ll = B.go(a); r.append(mix(per(a, oo, fg), 2))
        r = np.array(r); J[f"x{x0}_{f}"] = r.tolist(); print(f"simulated share {x0} of clusters with f {f}: fitted share {r[:, 0].round(2)} gain {r[:, 1].round(1)}", flush=True)
    json.dump(J, open(U.O + "lim.json", "w"))
