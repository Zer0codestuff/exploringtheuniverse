"""lmcmeet.py test | real | mocks N | inject N : blind meeting point search, see lib/meet.py"""
import os, sys, time, json; os.environ["NUMBA_NUM_THREADS"] = "4"; H = "nodes/lmc-hypervelocity-stars-from-disc"; sys.path.insert(0, H + "/lib"); import numpy as np, pandas as pd, lmcsim as L, model as M, meet as E
P = lambda *a: print(*a, flush=True); g = np.random.default_rng(21); st = M.sample(); runs = M.Runs(st, M.dust()); s = L.Sim(dt=1.); o = E.Meet(s, runs, g); P("hand", o.hand, "detectability by time", np.round(o.sel.mean((1, 2))[::3], 4)); lm, mi = (E.outward(st[st.field == k]).copy() for k in ("lmc", "mir")); b = pd.read_csv(H + "/cache/boss.csv"); b = b[(b.v_rad > -900) & (b.e_v_rad < 60)].sort_values("snr").drop_duplicates("gaia_dr3_source_id", keep="last"); lm["rv"] = lm.source_id.map(b.set_index("gaia_dr3_source_id").v_rad); mi["rv"] = np.nan; gr = lm.G[lm.rv.notna()].values; P("stars", len(lm), len(mi), "with velocity", len(gr))
o.level(lm, g); F = M.Fit(s, st, runs); W = F.fit()[0]; near = pd.concat([E.outward(F.near[c]).assign(w=W[i] / (F.D[i].sum() if i < 5 else F.S.sum()), c=str(c)) for i, c in enumerate([*M.CL, "smc"])]); eo = st[st.field == "lmc"].sort_values("G"); P("runaways expected in the cut: disc %.0f, SMC %.0f" % (near.w[near.c != "smc"].sum(), near.w[near.c == "smc"].sum()), "| scale", o.Z, o.ZS)
def dress(m): m = m.copy(); m["ep"] = eo.ep.values[(np.searchsorted(eo.G.values, m.G) + g.integers(-30, 31, len(m))).clip(0, len(eo) - 1)]; rv = m.rv.values.copy(); k = np.zeros(len(m), bool); [k.__setitem__(np.where(k, 99, np.abs(m.G.values - q)).argmin(), True) for q in gr]; m["rv"] = np.where(k, rv, np.nan); return m
col = ["gl", "gb", "ml", "mb", "ep", "G", "rv", "th", "v", "phi"]
def mock(add=None): n = len(lm) - len(mi) - (0 if add is None else len(add)); m = near.sample(n, weights="w", random_state=int(g.integers(1 << 31))); m = m if add is None else pd.concat([m, add]); return pd.concat([dress(m)[col], mi[col]], ignore_index=True)
def run(d, N=20000): r = o.scan(o.density(d, g, N)); return [r["A"][k] for k in ("TS", "n", "x", "y", "t")] + [r["B"][k] for k in ("TS", "n", "x", "y")]
def cluster(k, burst):
    """k outward stars from one place in the disc (radius from the disc law), in one 10 Myr window or at any time"""
    while True:
        r, f = g.gamma(2, s.RD), g.uniform(0, 2 * np.pi)
        if r > 5: continue
        x0, y0 = r * np.cos(f), r * np.sin(f); c = L.Sim.__new__(L.Sim); c.__dict__.update(s.__dict__)
        def launch(kind, N, sp, g_, k0, off=0): un = g_.normal(size=(N, 3)); un /= np.linalg.norm(un, axis=1)[:, None]; a = f + s.vrot * min(r / 2.5, 1) / r * k0 * s.dt * L.KP * o.hand; d = r * (np.cos(a)[:, None] * s.e1 + np.sin(a)[:, None] * s.e2); return s.P[k0] + d, s.W[k0] - s.vrot * min(r / 2.5, 1) / r * np.cross(s.nz, d) + un * sp[:, None]
        c.launch = launch; d = E.outward(runs(c, "disc", 200, 500, 60000, g, pw=-3.)[0]); t0 = g.uniform(10, 80); d = d[d.tf.between(t0, t0 + 10)] if burst else d[d.tf < 100]
        if len(d) >= k: return d.sample(k, random_state=int(g.integers(1 << 31))), (x0, y0, t0)
if __name__ == "__main__":
    k = sys.argv[1]; t0 = time.time()
    if k == "test":
        for N in (15000, 30000, 60000): t0 = time.time(); m, w = cluster(20, True); q = mock(m); P(N, "injected 20 at", np.round(w, 1), "found", np.round(run(q, N), 1), "%.0fs" % (time.time() - t0))
        m, w = cluster(20, False); P("steady 20 at", np.round(w[:2], 1), np.round(run(mock(m)), 1)); P("null", np.round(run(mock()), 1))
    if k == "real":
        json.dump([run(lm[col]) for _ in range(5)], open("data/dynamics/lmc/meet_real5.json", "w"))      # same settings as the mocks, 5 random seeds: use the median
        r = o.scan(o.density(lm, g, 120000), True); np.savez("data/dynamics/lmc/meet_real.npz", **{f"{a}_{b}": v for a, z in r.items() for b, v in z.items()}, ids=lm.source_id.values); [P(a, {b: np.round(v, 2) for b, v in z.items() if b not in ("map", "mem")}, "sky", np.round(E.on_sky(o, z["x"], z["y"]), 2)) for a, z in r.items()]
    if k == "null":
        R = {"mock": [], "shuffled": []}
        for i in range(int(sys.argv[2])):
            R["mock"].append(run(mock())); R["shuffled"].append(run(E.shuffled(lm[col], g))); json.dump(R, open("data/dynamics/lmc/meet_null.json", "w")); i % 20 or P(i, "%.0fs" % (time.time() - t0))
    if k == "inject":
        R = []
        for i in range(int(sys.argv[2])):
            for n in (3, 5, 8, 12, 20):
                for burst in (True, False): m, w = cluster(n, burst); R.append([n, burst, *w, *run(mock(m))]); json.dump(R, open("data/dynamics/lmc/meet_inj.json", "w"))
        P("done %.0fs" % (time.time() - t0))
