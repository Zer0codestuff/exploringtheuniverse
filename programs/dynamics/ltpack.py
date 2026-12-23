"""Package nodes/light-test-dark-companions-dr4: tables and a self-contained copy of the light test"""
import sys, re, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]; import lightfam as F, mlr
N = "nodes/light-test-dark-companions-dr4/"; O = F.O
z = np.load(mlr.F); g = np.linspace(1, 16, 301); pd.DataFrame(dict(M_G=g, mass=mlr.mass(g))).round(6).to_csv(N + "lib/mass.csv", index=False); pd.DataFrame(np.c_[F.MS, F.TS], columns=["mass", "G", "BP", "RP", "J", "H", "Ks", "W1", "W2"]).round(5).to_csv(N + "lib/dwarfs.csv", index=False)
s = open("programs/dynamics/lightfam.py").read(); s = s[:s.index('if __name__ == "__main__"')]
a = s.index("def sed():"); b = s.index("MS, TS = sed()"); s = s[:a] + '''H_ = os.path.dirname(os.path.abspath(__file__)) + "/"; _m = pd.read_csv(H_ + "mass.csv")
class mlr:
    mass = staticmethod(lambda MG: np.exp(np.interp(MG, _m.M_G.values, np.log(_m.mass.values))))      # mass of a dwarf from absolute G (main sequence corrected with Gaia DR4 dynamical masses)
def sed(): t = pd.read_csv(H_ + "dwarfs.csv").values; return t[:, 0], t[:, 1:]      # absolute magnitudes against mass, from the table of E. Mamajek
''' + s[b:]
s = s.replace('sys.path[:0] = ["programs/dynamics", "."]\n', "\n").replace("import mlr\n", "").replace('O = "data/dynamics/light/"; ', ""); s = re.sub(r'V = os\.environ\.get\("FEAT", "A"\); VT = .*\n', 'V = os.environ.get("FEAT", "A")\n', s); open(N + "lib/lightfam.py", "w").write(s)
c = ["ra", "dec", "pmra", "pmdec", "b", "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "mh_gspphot", "azero_gspphot", *F.BN, *F.SG, "tq", "cc_flg", "tsep", "w1sat", "ext_flg", "cc_flags", "wsep"]
q = pd.read_parquet(O + "quiet.parquet")[["source_id", "parallax"] + c]; q.round(5).to_csv(N + "quiet_light.csv.gz", index=False)
d = pd.read_parquet(O + "gams.parquet"); u = pd.read_csv(O + "gams_ptr05.csv", usecols=["source_id", "amrf", "sigma_amrf", "gamma"]); d = d.drop(columns="amrf").merge(u, on="source_id"); A = pd.read_parquet(O + "gams_q.parquet").set_index("source_id"); d["p_dark_A"] = d.source_id.map(A.qA).round(3); d["p_dark_B"] = d.source_id.map(A.qB).round(3); K = [pd.read_parquet(O + f"gams_open{v}.parquet").set_index("source_id") for v in ("", "_B")]; d["K_light_A"], d["K_light_B"] = (d.source_id.map(k.xK).round(4) for k in K)
d[["source_id", "parallax_corrected", "period", "eccentricity", "eccentricity_error", "m1", "m2", "gamma", "amrf", "sigma_amrf", "q_min", "sigma_q_min", "m1_lower", "m1_upper", "p_tr", "nss_solution_type", "significance", "p_dark_A", "p_dark_B", "K_light_A", "K_light_B"] + c].round(5).to_csv(N + "gams_light.csv.gz", index=False); print(len(q), len(d))
# orbits, selection, velocities
import gamsfit as G, gamsrv as R, os
sm = G.sample(); r = pd.read_parquet(O + "gamsfit.parquet"); x = r[r.kind == "data"].merge(sm[["source_id", "P", "e", "A"]].rename(columns=dict(P="P_dr4", e="e_dr4", A="A_dr4")), on="source_id"); x["ok"] = (x.j < .5) & (x.x2 < 1.5) & ((x.e - x.e_dr4).abs() < .15); x[["source_id", "group", "m2", "M1", "P_dr4", "e_dr4", "A_dr4", "P", "e", "plx", "A", "j", "x2", "n", "ok"]].round(5).to_csv(N + "own_orbits.csv", index=False); print("own orbits", len(x), x.ok.sum())
s = pd.read_parquet(O + "gamssel.parquet"); s[["source_id", "group", "m2", "M1", "P", "e0", "e", "A0", "A", "sA", "Atr", "sig", "ee", "ps", "quality", "sel", "m"]].round(4).to_csv(N + "selection.csv.gz", index=False)
l = pd.read_parquet(O + "orb.parquet"); l = l[~l.dark & l.P.between(1, 5.5) & (l.sg > 15)]; l[["source_id", "P", "e", "M1", "vol"]].round(4).to_csv(N + "luminous.csv.gz", index=False); print("luminous", len(l))
v = pd.read_parquet(O + "gamsrv.parquet"); V = R.rv(pd.read_parquet(O + "gams_rv.parquet")); ok = set(x[x.ok].source_id); v = v[v.source_id.isin(ok)].sort_values("m2").reset_index(drop=True); X = {}; o = []
n = pd.read_parquet(O + "gams_nss.parquet").dropna(subset=["parallax"]); zp = sm.merge(n[["source_id", "parallax", "period"]].rename(columns=dict(parallax="pn", period="pp")), on="source_id"); zp = zp[(zp.pp / zp.period - 1).abs() < .01].drop_duplicates("source_id").set_index("source_id"); zp = zp.plx / zp.pn
for a in v.itertuples(): X[a.source_id] = R.astro(int(a.source_id), a.P, 2)[1]
U = lambda i, t: R.vz(np.exp(X[i][0]), min(max(X[i][1], 0), .97), X[i][2], X[i][3:7], X[i][9] * zp.get(i, 1.), t)
for gr in (v[(v.group == "heavy") & (v.e > .3)], v[~((v.group == "heavy") & (v.e > .3))]):
    I = gr.source_id.tolist()
    for k, i in enumerate(I): t, w, e = V[i]; o.append(pd.DataFrame(dict(source_id=i, t=t, rv=w, rv_err=e, predicted=U(i, t), **{f"other{q}": U(I[(k - q) % len(I)], t) for q in (1, 2, 3)})))
pd.concat(o).round(4).to_csv(N + "velocities.csv.gz", index=False); v["K"] = v.K / v.source_id.map(zp).fillna(1.); v[["source_id", "group", "m2", "M1", "P", "e", "K", "Kerr", "phot_g_mean_mag", "nss_solution_type"]].round(4).to_csv(N + "velocity_stars.csv", index=False); print("velocity stars", len(v))
