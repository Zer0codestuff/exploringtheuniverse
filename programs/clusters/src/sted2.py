import re, glob, sys, numpy as np, pandas as pd
sys.path[:0] = ["programs/clusters/src", "programs/allsky"]; import ocwide as W, pyarrow.parquet as pq
I = set(); [I.update(re.findall(r"\b\d{17,19}\b", open(f, errors="ignore").read())) for f in glob.glob("data/clusters/lit/ed2b/2306.02756/*.tex") + glob.glob("data/clusters/lit/ed2/*.tex")]; I = np.array(sorted({int(i) for i in I} - {4318465066420528000})); X = pd.read_parquet("data/clusters/oc/storeidx.parquet"); O = []
for x in X.itertuples():
    w = I[(I >= x.lo) & (I <= x.hi)]
    if not len(w): continue
    s = pq.read_table(f"data/allsky/src/{x.name}.parquet", columns=["source_id", "g", "nueff", "ra0", "dec0"]).to_pandas(); s["row"] = np.arange(len(s)); s["file"] = x.name; t = pq.read_table(f"data/allsky/stat/{x.name}.parquet", columns=["nt", "plx", "eplx", "pmra", "pmdec", "c5"]).to_pandas(); s = pd.concat([s, t], axis=1); O.append(s[s.source_id.isin(w)])
a = pd.concat(O).drop_duplicates("source_id"); a["D"] = 1 / (a.plx + .035).clip(lower=.1); a["sid"] = 900; a["role"] = 1; a["G0"] = a.g; a["c0"] = np.nan; a["MG"] = a.g - 5 * np.log10(a.D * 100); a["evolved"] = a.MG < 2.8; a = a[a.nt >= 40]; print("listed", len(I), "found", len(a), a[["g", "D", "MG"]].describe().round(2).to_string())
z = a.assign(plx=1 / a.D - .035, ID=900); d = pd.concat([W.job((n, g, 1, 16)) for n, g in z.groupby("file")]); d.to_parquet("data/clusters/st/wide_ed2.parquet"); a.to_parquet("data/clusters/st/sel_ed2.parquet")
