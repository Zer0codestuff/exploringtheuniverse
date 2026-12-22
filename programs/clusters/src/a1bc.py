"""Kill test A1b for the clusters: orbits injected into member giants, single-star solution refitted, the membership cuts (proper motion, parallax, radial velocity) applied again, then the detection rule.
a1bc.py nproc ninj -> data/clusters/a1bc.parquet"""
import sys, os, glob, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import fitlib as F, bhscan as B, wide as WD, inject as I, nbmask as N, compare as C, gctab as gt, a1b as A
from concurrent.futures import ProcessPoolExecutor
def ok(r, dp, dplx, inf, dv_r):
    q = A.cat(inf); D = r["D"]; dv = 4.7405 * D * np.hypot(r["pmra"] + dp[0] - r["qa"], r["pmdec"] + dp[1] - r["qd"]); edv = r["edv"] * q; z = (r["parallax"] + dplx + .035 - 1 / D) / np.hypot(np.hypot(r["parallax_error"] * q, .025), .03 / D)
    return bool((dv < min(2.5 * r["vesc"], 80) + 2 * edv) and abs(z) < 5), bool(dv < 3 * np.sqrt(2) * np.sqrt(r["sl"] ** 2 + edv ** 2 / 2 + 9)), bool(np.isnan(r["drv"]) or abs(r["drv"] + dv_r) < 2.5 * np.sqrt(r["sl"] ** 2 + r["radial_velocity_error"] ** 2 + 16))
def job(a):
    i, g, r, ni = a; g = g.sort_values("t"); t, th, fw, y, se = B.prep(g); w = 1 / se ** 2; X = F.base(t, th, fw, 1); rg = np.random.default_rng(int(i) % 999999761); R = []
    def five(yy): k, _ = B.robust(t, th, fw, yy, se, lambda k: yy - X @ F.lin(t[k], th[k], fw[k], yy[k], w[k], 1, 0., -1.)[1]); c, p, *_ = F.lin(t[k], th[k], fw[k], yy[k], w[k], 1, 0., -1.); return p, np.sqrt(c / (k.sum() - 5))
    p0, u0 = five(y)
    for _ in range(ni):
        P = np.exp(rg.uniform(np.log(.4), np.log(400))); e = rg.uniform(0, .95); ci = rg.uniform(-1, 1); M2 = rg.uniform(.1, .8); ph, om, Om = rg.uniform(), rg.uniform(0, 6.2832), rg.uniform(0, 6.2832); h = g.copy(); h["w"] = h.w + I.orbit(h.t.values, h.th.values, r["D"], .8, M2, P, e, ph, ci, om, Om); p, u = five(h.w.values)
        n = int(np.nan_to_num(r["rv_nb_transits"], nan=1)); tt = rg.choice(t, max(min(n, len(t)), 1), replace=False); E = np.array([F.ecc_E(2 * np.pi * (x / P - ph), e) for x in tt]); nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2)); K = 29.785 * M2 * np.sqrt(1 - ci ** 2) / (.8 + M2) ** (2 / 3) / P ** (1 / 3) / np.sqrt(1 - e * e)
        m, pm, rv = ok(r, (p[3] - p0[3], p[4] - p0[4]), p[2] - p0[2], max(1, u / u0), np.median(K * (np.cos(nu + om) + e * np.cos(om)))); o = WD.test(h, r["D"]); R.append(dict(source_id=i, iP=P, iM2=M2, mem=m, pm=pm, rv=rv, det=A.rule(o), P=o["P"], T7=o["T7"], To=o["To"]))
    return R
if __name__ == "__main__":
    npr, ni = int(sys.argv[1]), int(sys.argv[2]); c, _ = C.load(); d = c[(c.kind == "data") & (c.T7 < 20) & (c.To < 30)].drop_duplicates("source_id").set_index("source_id"); s = pd.read_parquet("data/clusters/stars.parquet").set_index("source_id").loc[d.index]; g = gt.load().set_index("name"); s["sl"] = d.sl; s["qa"] = g.pmra.reindex(s.cluster).values; s["qd"] = g.pmdec.reindex(s.cluster).values
    M = s[["D", "pmra", "pmdec", "qa", "qd", "edv", "vesc", "sl", "parallax", "parallax_error", "drv", "radial_velocity_error", "rv_nb_transits"]]; b0 = [ok(r, (0, 0), 0, 1, 0) for r in M.to_dict("records")]; print("all pass without an orbit:", np.array(b0).mean(0)); fs = sorted(glob.glob("data/clusters/ep/g1/*.parquet") + glob.glob("data/clusters/ep/g2/*.parquet")); L = []
    with ProcessPoolExecutor(npr) as ex:
        for b in range(0, len(fs), 80):
            o = f"data/clusters/a1bc.part{b//80}"
            if not os.path.exists(o):
                e = pd.concat([pd.read_parquet(x) for x in fs[b:b + 80]]); e = e[e.source_id.isin(d.index)].drop_duplicates(["source_id", "tid"]); J = []
                for i, q in e.groupby("source_id"):
                    q = q[~N.hit(N.neigh(d.cluster[i], i), q.th.values)]
                    if (~q.bl).sum() >= 40: J.append((i, q, M.loc[i].to_dict(), ni))
                pd.DataFrame([x for r in ex.map(job, J, chunksize=8) for x in r]).to_parquet(o); print(b, len(fs), len(J), flush=True)
            L.append(pd.read_parquet(o))
    r = pd.concat(L); r.to_parquet("data/clusters/a1bc.parquet"); x = r[r.det]; print("detected", len(x), "of", len(r), "| pass mem %.3f pm %.3f rv %.3f all %.3f" % (x.mem.mean(), x.pm.mean(), x.rv.mean(), (x.mem & x.pm & x.rv).mean()))
