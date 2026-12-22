"""Add the stars lost by the null trap to the base tables. Idempotent: starts from the copies in data/clusters/prenull/ that it makes on the first run."""
import os, sys, shutil, numpy as np, pandas as pd; sys.path.insert(0, "programs/clusters/src"); import props as PR; B, K = "data/clusters/", "data/clusters/prenull/"; os.makedirs(K, exist_ok=True)
def base(f): 
    if not os.path.exists(K + f): shutil.copy2(B + f, K + f)
    return pd.read_parquet(K + f)
w = pd.read_parquet(B + "wide_null_all.parquet"); cl, fd, c1 = (pd.read_parquet(B + f"null_{k}.parquet") for k in ("cl", "fd", "c1")); al = ((w.P - 1).abs() < .04) | ((w.P - .5).abs() < .015); w["det"] = ((w.T7 > 35) | ((w.To > 45) & ~al)) & (w.s2 < 2.5) & (w.A < 1.3)
def put(f, new): d = base(f); new = new[[c for c in new.columns if c in d.columns]]; o = pd.concat([d, new[~new.source_id.isin(d.source_id)]], ignore_index=True); o.to_parquet(B + f); print(f, len(d), "->", len(o)); return o
put("stars.parquet", cl); put("wide.parquet", w[w.source_id.isin(cl.source_id)].drop(columns="det"))
m = fd[fd.matched]; put("field_sel.parquet", m.assign(k=0)); put("wide_field.parquet", w[w.source_id.isin(m.source_id)].drop(columns="det")); r = fd[fd.vphi < 0]; put("retro.parquet", r)
F = base("fieldall.parquet"); z = fd[(fd.vphi < 0) | fd.matched]; j = w[w.source_id.isin(z.source_id)].merge(z.drop(columns=["ruwe"]), on="source_id"); put("fieldall.parquet", j)
h = PR.harris()[["feh", "ebv", "vhb", "dmv"]]; a = cl[["source_id", "cluster", "D", "phot_g_mean_mag", "bp_rp"]].join(h, on="cluster"); f = fd[["source_id", "cluster", "D", "phot_g_mean_mag", "bp_rp", "l", "b", "vt"]].copy(); f["ebv"] = PR.sfd(f.l.values, f.b.values); f["feh"] = np.nan; put("props.parquet", PR.fill(pd.concat([a, f], ignore_index=True)))
e = base("b2_expo.parquet"); s = pd.read_parquet(B + "stars.parquet", columns=["source_id", "rrh"]).set_index("source_id").rrh; q = []       # surroundings: the member of the same cluster at the most similar radius
for t in cl.itertuples():
    x = e[e.cluster == t.cluster]
    if len(x): y = x.iloc[(x.source_id.map(s) - t.rrh).abs().argmin()].copy(); y["source_id"] = t.source_id; q.append(y)
put("b2_expo.parquet", pd.DataFrame(q).astype({"source_id": np.int64}))
# first nitrogen sample: each lost normal giant enters with the share of normal giants that was drawn in its cell
src = open("programs/clusters/src/c1sel.py").read().split("S = [r]")[0]; import io, contextlib
with contextlib.redirect_stdout(io.StringIO()): G = {}; exec(src, G)
kk, n0 = G["kk"], G["n"]; c0 = base("c1.parquet"); n1 = c0[c0.norm.astype(bool)]; fr = pd.Series(kk(n1)).value_counts() / pd.Series(kk(n0)).value_counts(); no = c1[c1.norm].copy(); no["fr"] = np.nan_to_num(pd.Series(kk(no)).map(fr).values.astype(float)); no = no[np.random.default_rng(2).uniform(size=len(no)) < no.fr]; add = pd.concat([c1[c1.rich], no]); print("nitrogen: pool normals", len(n0), "drawn", len(n1), "lost normals drawn", len(no), "expected %.1f" % (c1[c1.norm].pipe(lambda x: pd.Series(kk(x)).map(fr).fillna(0).sum())), "pairs", w[(w.kind == "data") & w.source_id.isin(no.source_id)].det.sum())
b = pd.read_parquet("data/clusters/apogee_extra.parquet") if os.path.exists("data/clusters/apogee_extra.parquet") else None
from b3spec_tsv import tsv
t = tsv("data/clusters/apogee/mp_giants.tsv").dropna(subset=["GaiaEDR3"]).sort_values("SNREV", ascending=False).drop_duplicates("GaiaEDR3").set_index("GaiaEDR3"); t.index = t.index.astype("int64")
for c, k in (("Al", "[Al/Fe]"), ("Mg", "[Mg/Fe]"), ("Mn", "[Mn/Fe]")): add[c] = add.dr3.map(t[k])
add["vt"] = 4.7405 * add.D * np.hypot(add.pmra, add.pmdec); put("c1.parquet", add); put("wide_c1.parquet", w[w.source_id.isin(add.source_id)].drop(columns="det"))
