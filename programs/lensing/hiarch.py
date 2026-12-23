"""High resolution data at the positions of quasars: ESA HST archive, MAST, ESO (adaptive optics and spectra), ALMA, CADC (Gemini, HST), NRAO. usage: hiarch.py <csv with source_id,name,ra,dec> <out.csv>"""
import sys, io, json, requests, numpy as np, pandas as pd; from concurrent.futures import ThreadPoolExecutor
L = pd.read_csv(sys.argv[1]); AL = "https://almascience.eso.org/tap/sync"
def tap(u, q, t=90):
    for k in range(2):
        try:
            r = requests.post(u, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=t)
            if r.ok and not r.text.lstrip().startswith("<"): return pd.read_csv(io.StringIO(r.text))
            e = r.text[:80].replace("\n", " ")
        except Exception as x: e = str(x)[:80]
    raise RuntimeError(e)
def one(a):
    s, sv = a; ra, de, c = s.ra, s.dec, np.cos(np.radians(s.dec))
    try:
        if sv == "HST": d = tap("https://hst.esac.esa.int/tap-server/tap/sync", f"select observation_id, instrument_name, filter, exposure_duration, target_name, ra, dec, proposal_id, collection from ehst.archive where ra>{ra-.03/c} and ra<{ra+.03/c} and dec>{de-.03} and dec<{de+.03}"); 
        elif sv == "ESO": d = tap("https://archive.eso.org/tap_obs/sync", f"select instrument_name, filter, dataproduct_type p, s_resolution, t_exptime t, dp_id from ivoa.ObsCore where contains(point('',{ra},{de}),s_region)=1 and instrument_name not in ('OMEGACAM','VIRCAM')")
        elif sv == "ESOraw": d = tap("https://archive.eso.org/tap_obs/sync", f"select instrument instrument_name, dp_cat filter, dp_tech p, exposure t, dp_id from dbo.raw where ra between {ra-.004/c} and {ra+.004/c} and dec between {de-.004} and {de+.004} and dp_cat='SCIENCE' and instrument not in ('OMEGACAM','VIRCAM')")
        elif sv == "ALMA": d = tap(AL, f"select proposal_id, instrument_name, band_list filter, s_resolution, t_exptime t from ivoa.obscore where 1=contains(point('ICRS',{ra},{de}),s_region)")
        elif sv == "MAST":
            r = requests.post("https://mast.stsci.edu/api/v0/invoke", data=dict(request=json.dumps(dict(service="Mast.Caom.Filtered.Position", format="json", params=dict(columns="target_name,s_region,obs_collection,instrument_name,filters,t_exptime,proposal_id,obs_id,dataURL", filters=[dict(paramName="obs_collection", values=["HST", "JWST"])], position=f"{ra}, {de}, 0.01")))), timeout=100).json(); d = pd.DataFrame(r["data"]); d = d[~d.target_name.astype(str).str.upper().str.contains("^DARK|^BIAS|^INTFLAT|^FLAT|EARTH-CALIB|^ANY$")] if len(d) else d
        d.insert(0, "service", sv); d.insert(0, "name", s.name_); return d
    except Exception as e: return pd.DataFrame([dict(name=s.name_, service=sv, instrument_name="ERROR " + str(e)[:70])])
SV = sys.argv[3].split(",") if len(sys.argv) > 3 else ["HST", "MAST", "ESO", "ESOraw", "ALMA"]; L = L.rename(columns={"name": "name_"})
with ThreadPoolExecutor(5) as p: R = pd.concat(p.map(one, [(s, v) for s in L.itertuples() for v in SV]))
R.to_csv(sys.argv[2], index=False); e = R[R.instrument_name.astype(str).str.startswith("ERROR")]; print("errors", e.groupby(["service", "instrument_name"]).size().to_dict()); G = R[~R.index.isin([]) & ~R.instrument_name.astype(str).str.startswith("ERROR")]; print(G.groupby(["name", "service", "instrument_name", "filter"] if "filter" in G else ["name", "service", "instrument_name"], dropna=False).size().to_string()[:4500] if len(G) else "nothing")
