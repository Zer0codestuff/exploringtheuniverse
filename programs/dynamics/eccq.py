"""Eccentricity of heavy (0.95 to 2.0 Msun) against light (0.55 to 0.80) dark companions at 100 to 200 pc, P 4 to 30 yr, own fits, at equal orbit quality (order of 23 Dec).
Null for every comparison: heavy companions get the TRUE eccentricities of the light ones (deconvolved with the injections), then pass the same chain (selection and scatter)."""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]
D = "data/dynamics/vol/"; g = np.random.default_rng(4); T3 = [4077255953522605824, 5219699838168437504, 5267151117889973504]; bi = np.linspace(0, .95, 11)
import ids; d = ids.chk(pd.read_parquet(D + "final200.parquet")); d = d[d.dark & (d.sg > 15)]; used = set(pd.read_parquet(D + "held_an.parquet").source_id) | set(pd.read_parquet(D + "held3_an.parquet").source_id); d["seen"] = d.source_id.isin(used)
m = pd.read_parquet(D + "dcmock200.parquet"); m = m[m.P0.notna()]; m["ok"] = (m.dl > 15) & (m.jit < .5) & (m.e < .93) & (m.red < 2) & (m.Amin / m.A > .8) & (m.A < 1.1); m["ew"] = m.emin * 0; print("injections", len(m), "M2", m.M2.min().round(2), m.M2.max().round(2), "P", m.P0.min().round(1), m.P0.max().round(1), "e0", m.e0.max().round(2))
def em(e, q):      # true distribution of e from observed values, response and efficiency from injections q
    H = np.histogram2d(q.e0, q.e, [bi, bi], weights=q.ok.astype(float))[0]; N = np.histogram(q.e0, bi)[0]; R = H / np.maximum(N, 1)[:, None]; o = np.histogram(e, bi)[0] + 0.; f = np.ones(10) / 10
    for _ in range(300): f = f * (R @ (o / np.maximum(f @ R, 1e-9))) / np.maximum(R.sum(1), 1e-3); f /= f.sum()
    return f, R.sum(1)
def run(z, lab, pl, ph, mm):
    L = z[z.m2.between(.55, .8)]; H = z[z.m2.between(.95, 2.)]; ql, qh = mm[mm.M2.between(.55, .8) & mm.P0.between(pl, ph)], mm[mm.M2.between(.95, 1.6) & mm.P0.between(pl, ph)]
    if len(H) < 2: print(lab, "heavy", len(H)); return
    k = qh[qh.ok]; B = []; EL, EH = em(L.e.values, ql)[1], em(L.e.values, qh)[1]
    for i in range(4000):
        if i % 20 == 0: f, _ = em(L.e.values[g.integers(len(L), size=len(L))], ql)
        w = (f / np.maximum(np.histogram(qh.e0, bi)[0], 1))[np.clip(np.digitize(k.e0, bi) - 1, 0, 9)]; B.append(g.choice(k.e.values, len(H), p=w / w.sum()).mean())
    B = np.array(B); o = H.e.mean(); print(f"{lab}: light {len(L)} mean e {L.e.mean():.3f}; heavy {len(H)} mean e {o:.3f}; heavy with the e of the light ones through the chain {B.mean():.3f} +- {B.std():.3f}, p = {(1 + (B >= o).sum()) / 4001:.4f} | acceptance e < 0.3 / > 0.6: light {EL[:3].mean():.2f}/{EL[6:].mean():.2f} heavy {EH[:3].mean():.2f}/{EH[6:].mean():.2f}")
for nm, s in (("with the three", d), ("without the three", d[~d.source_id.isin(T3)])):
    print("==", nm)
    for l, z in (("all stars", s), ("not used in the 2 to 5.5 yr test", s[~s.seen])):
        run(z[z.P.between(4, 30)], l + ", P 4 to 30", 3, 35, m)
        run(z[z.P.between(4, 5.6)], l + ", P 4 to 5.6 (fully covered)", 3.5, 6.2, m); run(z[z.P.between(5.6, 9)], l + ", P 5.6 to 9", 5, 10, m); run(z[z.P.between(9, 30)], l + ", P 9 to 30", 8, 35, m)
        q = z[z.P.between(4, 30) & (z.Amin / z.A > .93)]; mq = m.copy(); mq["ok"] &= mq.Amin / mq.A > .93; run(q, l + ", pull known to 7%", 3, 35, mq)
