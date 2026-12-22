"""Kill test A1b: injections pushed through the complete FIELD selection. Parent = giants with vt > 100 km/s and looser parallax cuts.
For each star: is it in the sample as observed (single)? With an injected orbit: refit of the single-star solution, catalogue values shifted by the change, all cuts again, then the detection rule.
a1b.py sample | run nproc ninj | report"""
import sys, glob, os, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import fitlib as F, bhscan as B, wide as WD, inject as I
from concurrent.futures import ProcessPoolExecutor
gb, db = np.arange(10.5, 16.6, .5), np.array([1.5, 2.2, 3, 3.7, 4.4, 5, 5.7, 6.5, 7.5, 9, 14, 99])
def cuts(p, ep, a, b, G, vmin=200):
    D = 1 / (p + .035); vt = 4.7405 * D * np.hypot(a, b); M = G - 5 * np.log10(np.clip(D, .1, None) * 100)
    return (p > .03) & (p < .55) & (vt > vmin) & (p / ep > 7) & (ep < .04) & (M < 2.5) & (M > -3) & (D > 2.2) & (D < 9), D, vt
def cat(x): return np.interp(x, [1, 1.45, 1.8, 2.5, 4, 9], [1, 1.02, 1.07, 1.185, 1.30, 1.6])   # catalogue parallax_error growth against own unit-weight error growth, measured on the 583 real field binaries
def rule(o): return ((o["T7"] > 35) or (o["To"] > 45 and not (abs(o["P"] - 1) < .04 or abs(o["P"] - .5) < .015))) and o["s2"] < 2.5 and o["A"] < 1.3
def job(a):
    i, g, r, ni = a; g = g.sort_values("t"); t, th, fw, y, se = B.prep(g); w = 1 / se ** 2; X = F.base(t, th, fw, 1); R = []; rg = np.random.default_rng(int(i) % (1 << 60))
    k0, _ = B.robust(t, th, fw, y, se, lambda k: y - X @ F.lin(t[k], th[k], fw[k], y[k], w[k], 1, 0., -1.)[1]); p0 = F.lin(t[k0], th[k0], fw[k0], y[k0], w[k0], 1, 0., -1.)[1]
    in0, D0, vt0 = cuts(r["parallax"], r["parallax_error"], r["pmra"], r["pmdec"], r["G"]); o = WD.test(g, D0); d0 = rule(o); R.append(dict(source_id=i, kind="data", in_=bool(in0), det=d0, vt=vt0, D=D0, T7=o["T7"], To=o["To"], P=o["P"], A=o["A"]))
    if d0 or o["T7"] > 20 or o["To"] > 30: return R
    for _ in range(ni):
        P = np.exp(rg.uniform(np.log(.4), np.log(400))); e = rg.uniform(0, .95); ci = rg.uniform(-1, 1); M2 = rg.uniform(.1, .8); h = g.copy(); h["w"] = h.w + I.orbit(h.t.values, h.th.values, D0, .8, M2, P, e, rg.uniform(), ci, rg.uniform(0, 6.2832), rg.uniform(0, 6.2832)); yy = h.w.values
        k, _ = B.robust(t, th, fw, yy, se, lambda k: yy - X @ F.lin(t[k], th[k], fw[k], yy[k], w[k], 1, 0., -1.)[1]); p1, c1 = F.lin(t[k], th[k], fw[k], yy[k], w[k], 1, 0., -1.)[1], 0; p1 = p1 - p0
        inf = max(1, np.sqrt(F.lin(t[k], th[k], fw[k], yy[k], w[k], 1, 0., -1.)[0] / (k.sum() - 5)) / max(1e-9, np.sqrt(F.lin(t[k0], th[k0], fw[k0], y[k0], w[k0], 1, 0., -1.)[0] / (k0.sum() - 5))))   # the catalogue error grows with the excess scatter
        in1, D1, vt1 = cuts(r["parallax"] + p1[2], r["parallax_error"] * cat(inf), r["pmra"] + p1[3], r["pmdec"] + p1[4], r["G"]); o = WD.test(h, D1) if in1 else dict(T7=0, To=0, P=9, s2=1, A=0); R.append(dict(source_id=i, kind="inj", in_=bool(in1), det=rule(o), vt=vt1, D=D1, iP=P, iM2=M2, dplx=p1[2], inf=inf, T7=o["T7"], To=o["To"], P=o["P"], A=o["A"]))
    return R
if __name__ == "__main__":
    if sys.argv[1] == "sample":
        f = pd.read_parquet("data/clusters/field90.parquet"); f = f[(f.ipd_frac_multi_peak <= 5) & ~(f.ipd_gof_harmonic_amplitude > .3)]; z = cuts(f.parallax, f.parallax_error, f.pmra, f.pmdec, f.phot_g_mean_mag); f["in0"] = z[0]; print("parent", len(f), "in sample", f.in0.sum())
        s = pd.read_parquet("data/clusters/field_sel.parquet"); key = lambda x: np.digitize(x.phot_g_mean_mag, gb) * 100 + np.digitize(x.D, db); s["k"], f["k"] = key(s), key(f); w = (s.k.value_counts() / f[f.in0].k.value_counts()).dropna().rename("w"); f["w0"] = f.k.map(w)      # target weight: the matched sample
        f["w0"] = f.w0.fillna(0); o = f[(~f.in0)]; near = (o.vt > 150) | (o.parallax / o.parallax_error).between(5, 7) & (o.vt > 185) | (o.vt > 185); q = pd.concat([o[near].sample(min(near.sum(), 4500), random_state=1).assign(pw=near.sum() / min(near.sum(), 4500)), o[~near].sample(3000, random_state=2).assign(pw=(~near).sum() / 3000)]); print("outside: near edge", near.sum(), "far", (~near).sum())
        q.to_parquet("data/clusters/a1b_out.parquet"); w.to_frame().to_parquet("data/clusters/a1b_w.parquet"); q[["source_id", "D", "cluster"]].to_parquet("data/clusters/ep/list_field90.parquet"); print(q[["vt", "D", "pw"]].describe().round(2))
    if sys.argv[1] == "run":
        npr, ni = int(sys.argv[2]), int(sys.argv[3]); a = pd.read_parquet("data/clusters/a1b_out.parquet"); b = pd.read_parquet("data/clusters/field_sel.parquet").assign(pw=1.); S = pd.concat([a, b]).drop_duplicates("source_id").set_index("source_id").rename(columns=dict(phot_g_mean_mag="G")); C = S[["parallax", "parallax_error", "pmra", "pmdec", "G"]]
        fs = sorted(glob.glob("data/clusters/ep/field90/*.parquet") + glob.glob("data/clusters/ep/field/*.parquet")); L = []
        with ProcessPoolExecutor(npr) as ex:
            for b in range(0, len(fs), 60):
                o = f"data/clusters/a1b_v2.part{b//60}"
                if not os.path.exists(o): e = pd.concat([pd.read_parquet(x) for x in fs[b:b + 60]]); e = e[e.source_id.isin(S.index)]; J = [(i, g, C.loc[i].to_dict(), ni) for i, g in e.groupby("source_id") if (~g.bl).sum() >= 40]; pd.DataFrame([x for r in ex.map(job, J, chunksize=8) for x in r]).to_parquet(o); print(b, len(fs), len(J), flush=True)
                L.append(pd.read_parquet(o))
        pd.concat(L).drop_duplicates(["source_id", "kind", "iP"]).to_parquet("data/clusters/a1b_v2.parquet")
