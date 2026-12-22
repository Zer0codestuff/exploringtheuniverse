"""Tables and figure of nodes/ngc-3201-has-no-dark-halo"""
import re, json, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
O = "nodes/ngc-3201-has-no-dark-halo/"; D = "data/clusters/dm/"; K = []
def par(l, c): m = re.match(r"(?:NGC_\d+ )?(\d+) s1d.*chi2 stars ([\d.]+)/(\d+) dark (-?\d+) \[(-?\d+), (-?\d+)\]", l); return m and dict(cluster=c or l.split()[0], seed=int(m[1]), fitted=int(m[4]), error=(int(m[6]) - int(m[5])) / 2, chi2=float(m[2]), values=int(m[3]))
for l in open(D + "mocks/fit.log"):
    r = par(l, "NGC_3201")
    if r: K.append(dict(true=json.load(open(D + f"mocks/NGC_3201_{r['seed']}.key"))["Md50"] / 1e3, **r))
for f in ("other_a", "other_b"):
    for l in open(D + f"mocks/{f}.log"):
        r = par(l, None)
        if r and not any(k["cluster"] == r["cluster"] and k["seed"] == r["seed"] for k in K): K.append(dict(true=0., **r))
K = pd.DataFrame(K); K.to_csv(O + "mocks.csv", index=False); f0 = np.sqrt((((K.fitted - K.true) / K.error) ** 2)[K.cluster == "NGC_3201"].mean()); R = []
for l in ("jeans18b", "jeans18c"):
    s = open(D + l + ".log").read()
    for b in re.split(r"(?=^NGC_\d+ density)", s, flags=re.M):
        if not b.startswith("NGC"): continue
        n = b.split()[0]; j = json.loads(b[b.index("\n{") + 1:]); q = np.array(j["darkfree"]["Md50"]) / 1e3; m = K[K.cluster == n]; g = max(f0, np.sqrt((((m.fitted - m.true) / m.error) ** 2).mean()) if len(m) else 0); R.append(dict(cluster=n, dark=round(q[2], 1), formal=round((q[3] - q[1]) / 2, 1), factor=round(g, 2), error=round((q[3] - q[1]) / 2 * g, 1), chi2=j["stars"]["chi2"], values=j["ndata"], stars_mass=round(j["stars"]["M"][1])))
R = pd.DataFrame(R).drop_duplicates("cluster", keep="last"); R["limit"] = (R.dark.clip(lower=0) + 1.645 * R.error).round(0); C = pd.read_csv(O + "clusters.csv").set_index("name"); R["jacobi_peri_pc"] = R.cluster.map(C.rJperi).round(0)
note = {"NGC_5139": "crowded, errors underestimated, excess not explained", "NGC_7078": "crowded, errors underestimated", "NGC_6397": "tides at pericentre fake dark mass", "NGC_104": "fit prefers negative dark mass, model error"}; R["note"] = R.cluster.map(note).fillna(""); R["group"] = np.where(R.cluster.isin(["NGC_5139", "NGC_7078"]), "crowded", np.where(R.jacobi_peri_pc > 44, "wide", "tides")); R = R.sort_values("limit"); R.to_csv(O + "sample.csv", index=False); print(round(f0, 2)); print(R.to_string())
w = R[(R.group == "wide")]; W = 1 / w.error ** 2; print("wide group mean dark mass %.0f +- %.0f" % ((w.dark * W).sum() / W.sum(), W.sum() ** -.5), "without 47 Tuc", (lambda w: ((w.dark / w.error ** 2).sum() / (1 / w.error ** 2).sum(), (1 / w.error ** 2).sum() ** -.5))(w[w.cluster != "NGC_104"]))
