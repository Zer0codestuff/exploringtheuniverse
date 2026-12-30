"""Ultracool binaries with orbits of Dupuy and Liu (2017): true separation during the Gaia DR4 years against my pair fit of Gaia's raw images."""
import pandas as pd, numpy as np, glob, os; O = "data/lensing/realdbl/"
def rd(t): L = [l.rstrip("\n") for l in open(f"{O}dl17_table{t}.tsv", errors="replace") if l.strip() and not l.startswith("#")]; return pd.DataFrame([l.split("\t") for l in L[3:]], columns=L[0].split("\t")).apply(lambda c: c.str.strip())
p = rd(5); p = p[p.Type == "F"].drop_duplicates(["ID", "Prop"]); l = pd.read_csv(O + "list.csv"); l = l[l.tag == "UC"]; R = []
for x in l.itertuples():
    q = p[p.ID == x.name]; g = lambda s: float((list(q[q.Prop.str.contains(s, regex=False)].Median) + [np.nan])[0]); sm = lo = hi = np.nan
    if len(q):
        P, a, e, i, O_, w, lam = [g(s) for s in ("period P (yr)", "axis a (mas)", "ccentricity", "nclination i", "scending node", "eriastron {omega}", "ongitude at")]; t = np.linspace(2456863, 2458869, 200); i, O_, w, lam = np.radians([i, O_, w, lam]); M = lam - w + 2 * np.pi * (t - 2455197.5) / 365.25 / P; E = M.copy()
        for _ in range(60): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
        v = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2)); r = a * (1 - e * np.cos(E)); s = r * np.hypot(np.cos(v + w), np.sin(v + w) * np.cos(i)); sm, lo, hi = np.median(s), s.min(), s.max()
    f = O + f"f_{x.source_id}.csv"; z = pd.read_csv(f).iloc[0] if os.path.exists(f) else {}
    R.append(dict(name=x.name, G=x.g, amp=x.amp, own=z.get("mine"), true=sm, lo=lo, hi=hi, fit=z.get("sep"), share=z.get("f"), gain=z.get("pair"), blur=z.get("blur"), rchi=z.get("rchi")))
R = pd.DataFrame(R); R.to_csv(O + "ucsum.csv", index=False); print(R.round(2).to_string())
