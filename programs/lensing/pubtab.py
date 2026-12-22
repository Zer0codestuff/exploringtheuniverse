"""pubtab.py <dir with arXiv sources>   published parallax solutions from the tables of papers -> data/lensing/long/pub/papers.csv: name, ra, dec, source_id (0 if only a position), tE, piEN, piEE with 1 sigma errors (mean of + and -), chi2, solution, reference"""
import sys, re, numpy as np, pandas as pd
S = sys.argv[1]; D = "data/lensing/long/pub/"; O = []
def v(x):
    x = x.replace("$", "").replace("{", "").replace("}", "").replace("\\", "").strip(); n = re.match(r"([-+]?[\d.]+)", x); p, m = re.search(r"\^?\+([\d.]+)", x), re.search(r"_-([\d.]+)", x)
    return (float(n[1]), (float(p[1]) + float(m[1])) / 2) if n and p and m else (np.nan, np.nan)
def add(n, ra, de, sid, te, pn, pe, chi, sol, ref, t0=(np.nan, np.nan), u0=(np.nan, np.nan), g=0.): O.append(dict(t0=t0[0], t0_e=t0[1], u0=u0[0], u0_e=u0[1], g=g, name=n, ra=ra, dec=de, source_id=sid, tE=te[0], tE_e=te[1], pN=pn[0], pN_e=pn[1], pE=pe[0], pE_e=pe[1], chi2=chi, sol=sol, ref=ref))
rows = lambda f: [[c.strip() for c in re.sub(r"\\\\.*$", "", l).split("&")] for l in open(S + f, errors="replace").read().split("\n") if l.count("&") > 4]
for r in rows("/2611.24561/aa62676-26.tex"):   # Gaia alerts with follow-up, 2017 to 2019
    if len(r) == 11 and r[3].startswith("$"):
        if r[0]: last = (r[0], float(r[1]), float(r[2]))
        add(*last, 0, v(r[5]), v(r[6]), v(r[7]), float(r[9].split("/")[0]), r[10], "2611.24561", v(r[3]), v(r[4]), v(r[8])[0])
t = open(S + "/2407.13740/main.tex").read(); ids = {m[0]: (float(m[1]), float(m[2]), int(m[3])) for m in re.findall(r"(OB\d+)&([\d.]+)&(-[\d.]+)&.*&(\d{17,19})\\\\", t)}
for r in rows("/2407.13740/main.tex"):   # Spitzer sample
    if len(r) == 9 and r[1].startswith("$7") or len(r) == 9 and r[1].startswith("$8"):
        if r[0] in ids: last = r[0]
        add(last, *ids[last], v(r[3]), v(r[4]), v(r[5]), float(r[8].split("/")[0]), "+" if v(r[2])[0] > 0 else "-", "2407.13740", v(r[1]), v(r[2]), v(r[7])[0])
k = pd.read_csv(D + "kr24_best_solutions.csv", na_values="--"); x = pd.read_csv(D + "kr24_gdr3_prel_xmatch_list.csv").set_index("#SourceId"); c0 = k.columns[0]
for _, r in k.iterrows():   # DR3 dark lens candidates
    n = "GaiaDR3-ULENS-" + str(r[c0]).split("-")[0]
    if np.isfinite(r["pi_EN"]) and n in x.index: q = x.loc[n]; m = lambda c: (r[c], (r[f"err_{c}_pl"] + r[f"err_{c}_mn"]) / 2); add(n, q["RA[deg]"], q["Dec[deg]"], 0, m("t_E"), m("pi_EN"), m("pi_EE"), np.nan, str(r[c0]).split("-", 1)[1], "2401.13759", m("t_0"), m("u_0"), r["fb_G"] / (1 - r["fb_G"]))
z = {r[0]: r for r in ([c.strip() for c in re.sub(r"\\\\.*$", "", l).split("&")] for l in open(S + "/2112.07684/main.tex") if l.startswith("ZTF")) if len(r) == 4}
for r in rows("/2112.07684/main.tex"):
    if r[0] in z and len(r) > 9 and r[4].startswith("$"): add(r[0], float(z[r[0]][1]), float(z[r[0]][2]), 0, v(r[2]), v(r[4]), v(r[5]), float(r[10].split("/")[0]), "+" if v(r[3])[0] > 0 else "-", "2112.07684")
for f in ("table_high", "table_possible"):
    for r in rows(f"/2311.18627/{f}.tex"):
        if len(r) > 11 and r[4].startswith("$"):
            if "uparrow" not in r[0]: last = (r[0], float(r[2]), float(r[3]))
            if r[7].startswith("$"): add(*last, 0, v(r[6]), v(r[7]), v(r[8]), np.nan, "+" if v(r[5])[0] > 0 else "-", "2311.18627")
for l in """Gaia19dke 0 162.47 2.3 -0.0911 .0013 -0.1923 .0028 - 2309.03324
Gaia18ajz + 316 33 .145 .024 .060 .0125 + 2403.09006
Gaia18ajz - 346 25 -.0232 .0069 .0865 .0065 - 2403.09006
Gaia18cbf a 491.4 106.6 -.1192 .0279 -.0442 .008 - 2111.08337
Gaia18cbf b 453.7 142 -.1697 .0547 -.0257 .0056 - 2111.08337""".split("\n"):
    n, s, te, tee, pn, pne, pe, pee, u, ref = l.split(); A = pd.read_csv("data/lensing/known/gaia_alerts.csv", skipinitialspace=True); A.columns = [c.strip().lstrip("#") for c in A.columns]; a = A[A["Name"].str.strip() == n].iloc[0]; add(n, float(a["RaDeg"]), float(a["DecDeg"]), 0, (float(te), float(tee)), (float(pn), float(pne)), (float(pe), float(pee)), np.nan, s, ref)
o = pd.DataFrame(O); o.to_csv(D + "papers.csv", index=False); print(o.groupby("ref").name.agg(["size", "nunique"])); print("lost numbers:", o[["tE", "pN", "pE", "pN_e"]].isna().sum().to_dict())
