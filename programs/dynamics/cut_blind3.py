"""Stage 3: compare the own blind orbits with the DR4 list. Strong, well fitted, dark looking orbits: how many has DR4, by companion mass?"""
import cut_md as C, mlr; from cut_md import *
r = pd.read_parquet(D + "blind1.parquet"); r["MG"] = r.g + 5 * np.log10(r.plx) - 10; r["m1"] = mlr.mass(r.MG.values); r["f"] = (r.a / r.plx)**3 / r.P**2; r["m2"] = comp(r.f, r.m1); r["Sig"] = r.a / r.ea
o = pd.read_parquet("data/dynamics/third/orbits.parquet").sort_values("significance", ascending=False).drop_duplicates("source_id"); o["Po"] = o.period / YR; r = r.merge(o[["source_id", "Po", "significance", "a0", "eccentricity", "solution_type", "parallax", "parallax_error"]], on="source_id", how="left"); print(len(r), "in DR4 orbits", r.Po.notna().sum())
k = r.Po.notna() & (r.significance > 20) & r.Po.between(.3, 5.5) & (r.eccentricity < .3); q = r[k]; print("control, DR4 orbits with S > 20, e < 0.3:", len(q), "own period within 6%", (abs(q.P / q.Po - 1) < .06).mean().round(3), "own significance / DR4", (q.Sig / q.significance).median().round(2), "red0/red median", (q.red0 / q.red).median().round(1))
h = r[r.m1.between(.28, .50) & (r.plx > 2) & r.P.between(.3, 5.5) & (r.n >= 45)].copy(); h["gain"] = h.dchi2 / h.red / 5
for lab, k in (("fit good: chi2 falls to < 1/3 and < 6", (h.red < h.red0 / 3) & (h.red < 6)), ("fit fair: < 1/2 and < 12", (h.red < h.red0 / 2) & (h.red < 12))):
    print(lab)
    for lo, hi in ((.30, .36), (.36, .47), (.47, .52), (.52, .75)):
        x = h[k & h.m2.between(lo, hi) & (h.Sig > 20)]; m = x.Po.isna(); print(f"   companion {lo}-{hi}: own orbits {len(x)}, in DR4 {(~m).sum()}, missing {m.sum()}")
        if m.sum() and hi < .5: print(x[m][["source_id", "g", "n", "P", "a", "plx", "m1", "m2", "red0", "red", "Sig"]].round(3).head(15).to_string())
h.to_parquet(D + "blind2.parquet")
