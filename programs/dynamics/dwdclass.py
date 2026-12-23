"""Goal F, point 4: what is the companion of each valley pair? CatWISE, AllWISE, 2MASS against the white dwarf sequence, and the height above the sequence of single white dwarfs. dwdclass.py tag..."""
import sys, os, io, time, requests, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics", ".", "nodes/light-test-dark-companions-dr4/lib"]
import irsa; D = "data/dynamics/dwd/"
T = sys.argv[1:]; o = pd.read_parquet(D + "r2_" + "_".join(T) + ".parquet"); o = o[~o.red & o.a.between(.6, 7)].copy(); ir = pd.concat([pd.read_parquet(D + f) for f in ("ir.parquet", "ir_far.parquet", "ir_mid.parquet") if os.path.exists(D + f)]).drop_duplicates("source_id"); s = pd.read_parquet(D + "ir.parquet")
ref = s[(s.parallax_error < .1) & s.bp_rp.between(-.5, 1.4) & s.g.between(13.5, 16.5)].sample(700, random_state=4) if not os.path.exists(D + "catref.parquet") else None
if ref is not None: irsa.query(ref, "catwise_2020", "p.w1mpro_pm, p.w1sigmpro_pm, p.w2mpro_pm, p.w2sigmpro_pm", 1.).to_parquet(D + "catref.parquet")
w = ir[ir.source_id.isin(o.source_id)]; c = irsa.query(w, "catwise_2020", "p.w1mpro_pm, p.w1sigmpro_pm, p.w2mpro_pm, p.w2sigmpro_pm", 1.); R = s.set_index("source_id").join(pd.read_parquet(D + "catref.parquet")[["w1mpro_pm", "w2mpro_pm"]], how="inner"); R = R[~R.red]
def excess(x, col, y):
    g = R[col].notna() & R.bp_rp.notna(); q = R[g]; d = (q.bp_rp - x).abs().sort_values().index[:80]; v = q.g[d] - q[col][d]; m = v.median(); return y - m, 1.4826 * (v - m).abs().median()
sg = s[(s.parallax_error < .06) & (s.ruwe < 1.15) & s.bp_rp.notna()]; r = []
MD = dict(w1mpro_pm=(9.4, 10.6, 13.5), w2mpro_pm=(9.2, 10.2, 12.3), j_m=(11.0, 12.0, 14.5), k_m=(9.9, 10.7, 14.5))      # absolute magnitudes of 0.084 Msun (M8), of the hydrogen limit (L2 to L4) and of a T6 dwarf
for q in o.sort_values("a").itertuples():
    b = w[w.source_id == q.source_id].iloc[0]; d = np.abs(sg.bp_rp - b.bp_rp).sort_values().index[:150]; Z = sg.MG[d]; z = dict(source_id=q.source_id, g=q.g, plx=q.plx, a=q.a, e=q.e, pull=q.A, over=Z.median() - b.MG, over_s=1.4826 * (Z - Z.median()).abs().median()); f = 5 * np.log10(q.plx / 100)
    for col, src in (("j_m", b), ("k_m", b), ("w1mpro_pm", c.loc[q.source_id] if q.source_id in c.index else None), ("w2mpro_pm", c.loc[q.source_id] if q.source_id in c.index else None)):
        if src is None or not np.isfinite(src[col]): continue
        x, sc = excess(b.bp_rp, col, b.g - src[col]); m0 = src[col] + x      # magnitude expected for white dwarfs alone
        z["x_" + col[:2]] = x; z["s_" + col[:2]] = sc
        for n, M in zip(("M8", "Hlim", "T6"), MD[col]): z[f"{n}_{col[:2]}"] = 2.5 * np.log10(1 + 10**(-.4 * (M - f - m0)))
    r.append(z)
r = pd.DataFrame(r); r.to_csv(D + "class_" + "_".join(T) + ".csv", index=False); pd.set_option("display.width", 260); print(r[[c for c in r if c[:2] not in ("s_",) and c not in ("g",) and "T6" not in c]].round(2).to_string(index=False)); print("scatter of single stars", r[[c for c in r if c.startswith("s_")]].median().round(2).to_dict(), "T6 excess", r[[c for c in r if c.startswith("T6")]].median().round(2).to_dict())
