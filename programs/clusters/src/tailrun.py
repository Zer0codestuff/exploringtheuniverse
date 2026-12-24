"""Round 9 driver. tailrun.py real|fake|inj [shard nshard]  -> data/clusters/r9/out_<mode>_<shard>.jsonl (one line per cluster, restart safe). tailrun.py sum: sums of both sides only."""
import sys, os, json, numpy as np, pandas as pd; sys.path.insert(0, "programs/clusters/src"); import tail as T
R = T.R; c = T.C; V = T.VEL; sel = c[(c.Type == "o") & (c.logAge50 > 8) & (c.dist50 < 650) & (c.MassJ > 40) & c.index.isin(V.index[np.sqrt(V.eU**2 + V.eV**2 + V.eW**2) < .8])].sort_values("dist50"); ids = sel.index.values
if not os.path.exists(R + "secret.npy"): np.save(R + "secret.npy", np.random.default_rng().integers(0, 2, 20000))
sec = np.load(R + "secret.npy")
def fakes(i, rng):
    r = c.loc[i]; s = T.state(i); out = []
    for a, b in ((-1, 1), (1, -1), (-1, -1)):
        def st(s=s, a=a, b=b): x = s.copy(); R_ = np.hypot(x[0], x[1]); er = np.array([x[0] / R_, x[1] / R_]); vr = er[:, 0] @ x[3:5]; x[3:5] += (a - 1) * vr * er; x[5] *= b; return x
        out.append(("mirror%d%d" % (a, b), st(), 0.))
    if r.dist50 > 250:
        for f in rng.permutation(np.r_[np.arange(250, 601, 25), -np.arange(250, 601, 25)]):
            D = T.sky(T.turn(s, f / 8200))[2][0]
            if .8 * r.dist50 < D < 1.2 * r.dist50 and len(out) < 7: out.append(("turn%d" % f, s, f / 8200))
    return out
def go(i, rng, s=None, phi=0., asym=None, nin=0):
    old = T.state
    if s is not None: T.state = lambda c_: s
    try:
        m = T.setup(i, phi, rng); inj = None
        if asym is not None:
            s1 = m["s"].copy(); s1[3:, 0] += rng.normal(0, np.hypot(.3, V.loc[i, ["eU", "eV", "eW"]].values.astype(float))); kick = rng.uniform(.3, 1.2)                   # deliberately not the search model
            S, sd = T.spray(s1, max(c.MassJ[i], 40), c.rJpc[i], min(10**(c.logAge50[i] - 6), 600), 40000, rng, kick, asym); X = (S[:3] - m["s"][:3]) * 1e3; d = np.sqrt((X**2).sum(0)); w = np.flatnonzero((d > 20) & (d < 260)); al = m["ev"] @ X; inr = (d > 50) & (d < 200); w = rng.permutation(w)[:int(nin * len(w) / inr[w].sum())]; Y, ok = T.observe(m, S[:, w], rng); inj = Y[ok]; tr = [int(((al[w] > 0) & inr[w]).sum()), int(((al[w] < 0) & inr[w]).sum())]
        o = T.count(m, rng, inj); o["true"] = tr if asym is not None else None; return o
    finally: T.state = old
def rec(o, i): f = lambda x: [float(x[0]), float(x[1])][::(-1 if sec[i] else 1)]; return dict(N=f(o["N"]), B=f(o["B"]), Bsd=f(o["Bsd"]), comp=f(o["comp"]), true=f(o["true"]) if o["true"] else None, th=o["th"], stars=o["stars"])
if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "sum":
        d = pd.DataFrame([json.loads(l) for f in sorted(__import__("glob").glob(R + "out_real_*.jsonl")) for l in open(f)]); d["S"] = d.N.str[0] + d.N.str[1] - d.B.str[0] - d.B.str[1]; d["Bt"] = d.B.str[0] + d.B.str[1]; d["sg"] = d.S / np.sqrt(d.Bt + 1 + d.Bsd.map(lambda x: x[0]**2 + x[1]**2) / 8); print(len(d), "clusters, sum of both sides above 4 sigma:", (d.sg > 4).sum()); print(d.sort_values("dist")[["name", "dist", "S", "Bt", "sg", "th"]].round(1).to_string(index=False)); sys.exit()
    k, n = int(sys.argv[2]), int(sys.argv[3]); p = R + "out_%s%s_%d.jsonl" % (mode, os.environ.get("TAILTAG", ""), k); done = {(json.loads(l)["id"], json.loads(l)["kind"]) for l in open(p)} if os.path.exists(p) else set()
    for i in ids[k::n]:
        rng = np.random.default_rng(int(i) * 10 + dict(real=1, fake=2, inj=3)[mode]); r = c.loc[i]
        J = [("real", None, 0., None, 0)] if mode == "real" else [(a, s, f, None, 0) for a, s, f in fakes(i, rng)] if mode == "fake" else [("%s_q%.1f" % (a, q), s, f, (q - 1) / (q + 1), 120) for a, s, f in fakes(i, rng)[:2] for q in (1., 1.7)]
        for a, s, f, q, nin in J:
            if (int(i), a) in done: continue
            o = rec(go(i, rng, s, f, q, nin), i); o.update(id=int(i), name=r.Name, kind=a, dist=float(r.dist50), age=float(r.logAge50), mass=float(r.MassJ)); open(p, "a").write(json.dumps(o) + "\n")
        print(i, r.Name, flush=True)
    print("DONE", flush=True)
