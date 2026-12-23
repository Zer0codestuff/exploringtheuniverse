"""Round 7 (a): metallicity match in the chance rate. DR4 metallicities (GSP-Spec calibrated, else XP) of the 1,250 real fast stars; cluster [Fe/H] from Harris 2010. Fake cluster sets keep the metallicity of each cluster."""
import sys, os, re, glob, numpy as np, pandas as pd; sys.path.insert(0, "programs/clusters/src"); import bulk
D = "data/clusters/r7/"; f = pd.read_parquet(D + "fast.parquet"); f = f[(f.vgsr > 400) & (f.radial_velocity_error < 3) & (4.7405 * np.hypot(f.pmra, f.pmdec) / f.plx > 100)]; ids = list(f.source_id)
p = D + "fast_feh.parquet"
if not os.path.exists(p):
    a = bulk.get("Astrophysical_parameters/ApRvs", ids, ["source_id", "mh_gspspec_calib", "mh_gspspec_lower", "mh_gspspec_upper"]); b = bulk.get("Astrophysical_parameters/ApXp", ids, ["source_id", "mh_gspphot"]); pd.DataFrame({"source_id": ids}).merge(a, how="left").merge(b, how="left").to_parquet(p)
m = pd.read_parquet(p).drop_duplicates("source_id").set_index("source_id"); fe = m.mh_gspspec_calib.fillna(m.mh_gspphot); print("with GSP-Spec", m.mh_gspspec_calib.notna().sum(), "with any", fe.notna().sum(), "of", len(ids), "percentiles", np.nanpercentile(fe, [5, 25, 50, 75, 95]).round(2))
L = open("data/clusters/mwgc.dat").read().split("\n"); i = [k for k, l in enumerate(L) if "[Fe/H]" in l][0]; H = {}
norm = lambda s: re.sub(r"[^A-Z0-9]", "", s.upper().replace("TERZAN", "TER").replace("PALOMAR", "PAL"))
for l in L[i + 1:]:
    if 'v_r' in l or 'c        r_c' in l: break
    if l[13:18].strip().startswith("-") or re.match(r"^ [A-Z0-9].{11}\s*-?\d\.\d\d", l): 
        try: H[norm(l[:11])] = float(l[12:19])
        except ValueError: pass
assert H["NGC7078"] == -2.37 and H["NGC7089"] == -1.65 and min(H.values()) > -3 and max(H.values()) < .5
print("cluster metallicities", len(H), "M15", H.get("NGC7078"), "M2", H.get("NGC7089"))
R = []
for q in glob.glob(D + "pairs_*_400_gala_*_*.parquet"): x = pd.read_parquet(q); x["dir"] = os.path.basename(q).split("_")[1]; R.append(x)
r = pd.concat(R); r["fs"] = r.source_id.map(fe); r["fc"] = r.cluster.map(lambda c: H.get(norm(c))); r["match"] = (r.fs - r.fc).abs() < .2; r["known"] = r.fs.notna() & r.fc.notna(); r["real"] = (r.rot == 0) & (r.mir == 0)
s = r[~r.real].groupby(["dir", "rot", "mir"]).agg(n=("rt", "size"), known=("known", "sum"), match=("match", "sum")); print(s.groupby("dir").agg(["mean", "std"]).round(2).to_string()); t = r[~r.real & (r.dir == "past")]; print("match share among fake pairs with metallicity: %.3f" % (t.match.sum() / t.known.sum()), "so per 943 stars: %.2f" % (len(t) / 13 / len(ids) * 943 * t.match.sum() / t.known.sum()))
print(r[r.real].sort_values(["dir", "miss"])[["dir", "cluster", "source_id", "miss", "rt", "t", "vrel", "G", "plx", "eplx", "fs", "fc", "match"]].round(2).to_string(index=False))
