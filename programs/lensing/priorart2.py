"""Everything known at the position of new events: priorart2.py [--pass file.parquet | source_id ...] -> data/lensing/prior/<source_id>.txt. Gaia Alerts, OGLE EWS, KMTNet, MOA lists (local copies), VSX, VizieR (CfA mirror: all catalogues within 2 arcsec, titles with lens, variab or transient), ASAS-SN transient page, DR4 variability tables, Flywheel mirror and local papers (by source_id)."""
import os, re, sys, time, glob, requests, numpy as np, pandas as pd
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); os.chdir(R); sys.path[:0] = [R, R + "/programs/allsky"]; O = "data/lensing/prior"; os.makedirs(O, exist_ok=True)
import store, phot
def pos(s):
    for f in os.listdir(store.OUT + "/src"):
        a, b = phot.span(f.split("_")[0])
        if a <= s < b:
            x = pd.read_parquet(f"{store.OUT}/src/{f}", columns=["source_id", "ra0", "dec0"]); x = x[x.source_id == s]
            if len(x): return float(x.ra0.iloc[0]), float(x.dec0.iloc[0])
def deg(x, k):
    if pd.api.types.is_numeric_dtype(x): return x
    y = x.astype(str).str.split(':', expand=True); sg = np.where(y[0].str.strip().str.startswith('-'), -1., 1.); y = y.astype(float).abs(); return pd.Series(sg * k * (y[0] + y[1] / 60 + y[2] / 3600), index=x.index)
def lists():
    L = {}; a = pd.read_csv("data/lensing/known/gaia_alerts.csv"); a.columns = [c.strip().lower() for c in a]; c = [q for q in a if q.startswith("ra")][0]; d = [q for q in a if q.startswith("dec")][0]; L["Gaia Alerts"] = (pd.to_numeric(a[c], errors="coerce"), pd.to_numeric(a[d], errors="coerce"), a.iloc[:, 0].astype(str) + " " + a.iloc[:, -1].astype(str))
    for n, f in (("OGLE EWS", "data/ogle/ews.parquet"), ("KMTNet", "data/kmt/list.parquet"), ("MOA", "data/lensing/moa.csv")):
        a = pd.read_parquet(f) if f.endswith("parquet") else pd.read_csv(f); r = [q for q in a if q.lower() == "ra"][0]; d = [q for q in a if q.lower().startswith("de")][0]; L[n] = (deg(a[r], 15.), deg(a[d], 1.), a["ev"].astype(str) if "ev" in a else a.iloc[:, 0].astype(str))
    f = "data/lensing/known/asassn_transients.html"
    if not os.path.exists(f):
        try: r = requests.get("https://www.astronomy.ohio-state.edu/asassn/transients.html", timeout=120); open(f, "w").write(r.text) if r.ok else print("ASAS-SN page", r.status_code)
        except requests.RequestException as e: print("ASAS-SN page", type(e).__name__)
    if os.path.exists(f):
        m = []
        for w in re.split(r"<tr[^>]*>", open(f, errors="ignore").read(), flags=re.I):
            t = re.sub(r"<[^>]+>", " ", w); q = re.search(r"(\d\d?):(\d\d):([\d.]+)\s+([-+]?\d\d?):(\d\d):([\d.]+)", t)
            if q: m.append((" ".join(t.split())[:60], *q.groups()))
        print("ASAS-SN transients parsed", len(m))
        if m: L["ASAS-SN transients"] = (pd.Series([15 * (int(x[1]) + int(x[2]) / 60 + float(x[3]) / 3600) for x in m]), pd.Series([(-1 if x[4][0] == "-" else 1) * (abs(int(x[4])) + int(x[5]) / 60 + float(x[6]) / 3600) for x in m]), pd.Series([re.sub("<[^>]+>", "", x[0]).strip() for x in m]))
    return L
if __name__ == "__main__":
    ids = pd.read_parquet(sys.argv[2]).source_id.tolist() if sys.argv[1] == "--pass" else [int(x) for x in sys.argv[1:]]; L = lists(); V = [(os.path.basename(f), set(pd.read_parquet(f, columns=["source_id"]).source_id)) for f in glob.glob(store.OUT + "/cat/Vari*.parquet") if os.path.getsize(f) < 3e8]; T = [(f, open(f, errors="ignore").read()) for f in ["data/flywheel_all.md"] + glob.glob("data/papers/*.txt")]
    for s in ids:
        ra, de = pos(s); o = [f"{s} {ra:.5f} {de:.5f}"]
        for n, (r, d, e) in L.items(): x = 3600 * np.hypot((r - ra + 180) % 360 - 180, 0) * np.cos(np.radians(de)); q = np.hypot(x, 3600 * (d - de)); i = q.idxmin(); o.append(f"  {n}: nearest {e[i]} at {q[i]:.1f} arcsec" + ("   <<< MATCH" if q[i] < 5 else ""))
        try: v = requests.get("https://vsx.aavso.org/index.php", params=dict(view="api.list", ra=ra, dec=de, radius=.002, format="json"), timeout=60).json().get("VSXObjects"); o.append("  VSX: " + ("; ".join(f"{x['Name']} {x.get('VariabilityType')} {x.get('Period')}" for x in v["VSXObject"]) if isinstance(v, dict) and v.get("VSXObject") else "none"))
        except Exception as e: o.append("  VSX " + type(e).__name__)
        try:
            r = requests.get("https://vizier.cfa.harvard.edu/viz-bin/votable", params={"-source": "", "-c": f"{ra} {de}", "-c.rs": 2, "-out.max": 3, "-meta": 1}, timeout=120); c = re.findall(r'<RESOURCE[^>]*name="([^"]+)"[^>]*>\s*<DESCRIPTION>([^<]+)', r.text); o.append("  VizieR: %d catalogues; " % len(c) + "; ".join(f"{a} {b}" for a, b in c if re.search("lens|variab|transient|event|long-period", b, re.I)))
        except Exception as e: o.append("  VizieR " + type(e).__name__)
        o.append("  DR4 tables: " + ", ".join(n for n, q in V if s in q)); o.append("  text: " + ", ".join(f for f, t in T if str(s) in t)); open(f"{O}/{s}.txt", "w").write("\n".join(o)); print("\n".join(o), flush=True); time.sleep(1)
