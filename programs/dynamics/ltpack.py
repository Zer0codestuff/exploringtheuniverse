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
