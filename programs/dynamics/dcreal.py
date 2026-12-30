"""Check of the injected completeness of the 100 pc census with REAL known systems: spectroscopic orbits (SB9), whose period, eccentricity and velocity curve do not come from Gaia.
Observed: share of the known binaries that reaches 'selected' and 'measured' in the census. Predicted: the same share of planted one-star companions with like P, e and K1. dcreal.py"""
import sys, glob, numpy as np, pandas as pd
sys.path[:0] = ["programs/dynamics", "."]
import dcmock as M, dcfinal as F
from scipy.spatial import cKDTree
from sklearn.neighbors import NearestNeighbors
D = F.D; rng = np.random.default_rng(5)


def tab(n): L = [l for l in open(f"data/dynamics/prop/sb9_{n}.tsv").read().splitlines() if l and l[0] != "#"]; h = L[0].split("\t"); return pd.DataFrame([[c.strip() for c in l.split("\t")] for l in L[3:]], columns=h)
def sx(a, h): v = a.str.split(" ", expand=True).astype(float); return (v[0].abs() + v[1] / 60 + v[2] / 3600) * np.where(a.str.startswith("-"), -1, 1) * h
def xyz(r, d): r, d = np.radians(r), np.radians(d); return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]



m, o = tab("main"), tab("orbits"); m = m[m.RAJ2000.str.count(" ").eq(2) & m.DEJ2000.str.count(" ").eq(2)].copy(); m["ra"], m["dec"] = sx(m.RAJ2000, 15), sx(m.DEJ2000, 1)
for c in ("Per", "e", "K1", "Grade"): o[c] = pd.to_numeric(o[c], errors="coerce")
o["P"] = o.Per / 365.25; o = o.sort_values("Grade", ascending=False).drop_duplicates("Seq").merge(m[["Seq", "ra", "dec", "Name", "mag1"]], on="Seq"); o = o[o.P.between(2.5, 100) & (o.K1 > 0) & o.e.notna()]
s = M.fgk(); v = pd.concat([pd.read_parquet(f, columns=["source_id", "pmra", "pmdec"]) for f in glob.glob(D + "vol_*_*.parquet")]).drop_duplicates("source_id"); s = s.merge(v, on="source_id"); cd = np.cos(np.radians(s.dec)); r0, d0 = s.ra - s.pmra.fillna(0) * 17.5 / 3.6e6 / cd, s.dec - s.pmdec.fillna(0) * 17.5 / 3.6e6
dd, i = cKDTree(xyz(r0, d0)).query(xyz(o.ra, o.dec)); sep = np.degrees(dd) * 3600; o["source_id"], o["sep"], o["Gg"] = s.source_id.values[i], sep, s.raw_g_mean_mag.values[i]; o["M1"], o["sg"], o["aau"], o["plx"] = [s[c].values[i] for c in ("M1", "sg", "aau", "parallax")]
o["mag1"] = pd.to_numeric(o.mag1, errors="coerce"); o = o[(o.sep < 3) & ((o.mag1 - o.Gg).abs().fillna(0) < 1)].sort_values("Grade", ascending=False).drop_duplicates("source_id"); f = pd.read_parquet(D + "final.parquet").set_index("source_id")
o["sel"] = (o.sg > 15) & (o.aau > .02) & (o.plx > 10); o["fit"] = o.source_id.isin(f.index); o["meas"] = o.source_id.map(f.meas).fillna(False).astype(bool); o["okf"] = o.source_id.map(f.ok).fillna(False).astype(bool); o["Pf"], o["ef"] = o.source_id.map(f.P), o.source_id.map(f.e)
q = F.mocks(); q = q[q.kind == "ms"].copy(); q["K1"] = 29.785 * q.M2 / (q.M1 + q.M2) ** (2 / 3) * q.P0 ** (-1 / 3) * np.sqrt(1 - q.ci ** 2) / np.sqrt(1 - q.e0 ** 2)
X = lambda P, e, K, m1: np.c_[np.log(P) / .3, np.asarray(e) / .15, np.log(K) / .3, np.asarray(m1) / .3]; nn = NearestNeighbors(n_neighbors=25).fit(X(q.P0, q.e0, q.K1, q.M1)); j = nn.kneighbors(X(o.P, o.e, o.K1, o.M1))[1]
q["okf"] = q.ok; q["insel"] = q.sel & q.in_sample.fillna(False).astype(bool)
for a, b in (("psel", "insel"), ("pok", "okf"), ("pmeas", "meas")): o[b.replace("insel", "psel") if a == "psel" else a] = q[b].values.astype(float)[j].mean(1)
print("SB9 orbits of 2.5 to 100 yr among the 57,000 FGK dwarfs of the census:", len(o))
for lo, hi in ((2.5, 4), (4, 7), (7, 12), (12, 30), (30, 100), (2.5, 12), (2.5, 100)):
    k = o[o.P.between(lo, hi)]
    if not len(k): continue
    print(f"P {lo} to {hi} yr: {len(k)}")
    for a, b in (("sel", "psel"), ("okf", "pok"), ("meas", "pmeas")): e = k[b]; print(f"   {a:5s} observed {k[a].sum():3d}, predicted {e.sum():6.1f} +- {np.sqrt((e * (1 - e)).sum()):.1f}")
k = o[o.meas]; print("periods of the measured ones, fit / SB9: median %.3f, within 10%%: %d of %d, 10 yr or less: %d of %d" % ((k.Pf / k.P).median(), ((k.Pf / k.P - 1).abs() < .1).sum(), len(k), ((k.Pf / k.P - 1).abs() < .1)[k.P < 10].sum(), (k.P < 10).sum())); o.to_parquet(D + "dcreal.parquet")
