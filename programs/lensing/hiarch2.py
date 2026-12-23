"""Gemini, Keck (KOA), NRAO, SDSS/BOSS spectra and DESI spectra at the positions of quasars. usage: hiarch2.py <csv with source_id,name,ra,dec> <out.csv> [services]"""
import sys, io, requests, numpy as np, pandas as pd; from concurrent.futures import ThreadPoolExecutor
L = pd.read_csv(sys.argv[1]).rename(columns={"name": "name_"})
def tap(u, q, t=90, m="post"):
    f = requests.post if m == "post" else requests.get; k = dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q, format="csv", lang="ADQL", request="doQuery", query=q)
    k = {a: b for a, b in k.items() if a.isupper()}; r = f(u, **({"data": k} if m == "post" else {"params": k}), timeout=t)
    if not r.ok or r.text.lstrip().startswith("<"): raise RuntimeError(r.text[:300].replace("\n", " "))
    return pd.read_csv(io.StringIO(r.text))
def one(a):
    s, sv = a; ra, de = s.ra, s.dec; c = np.cos(np.radians(de))
    for k in range(2):
        try:
            if sv == "Gemini":
                r = requests.get(f"https://archive.gemini.edu/jsonsummary/canonical/ra={ra:.5f}/dec={de:.5f}/sr=30/OBJECT/science", timeout=90).json(); d = pd.DataFrame(r)
                if len(d): d = d.rename(columns=dict(instrument="instrument_name", filter_name="filter"))[["instrument_name", "filter", "exposure_time", "program_id", "object", "ut_datetime", "adaptive_optics", "mode", "filename"]]
            elif sv == "Keck":
                d = []
                for t in ("nirc2", "osiris", "esi", "deimos", "lris", "hires", "nirspec", "mosfire", "kcwi"):
                    x = tap("https://koa.ipac.caltech.edu/TAP/sync", f"select koaid, ra, dec from koa_{t} where ra > {ra-.006/c} and ra < {ra+.006/c} and dec > {de-.006} and dec < {de+.006}", m="get"); x["instrument_name"] = t; d.append(x)
                d = pd.concat(d)
            elif sv == "NRAO": d = tap("https://data-query.nrao.edu/tap/sync", f"select instrument_name, target_name, project_code, s_ra, s_dec, freq_min, t_exptime, configuration from tap_schema.obscore where s_ra > {ra-.02/c} and s_ra < {ra+.02/c} and s_dec > {de-.02} and s_dec < {de+.02}")
            elif sv == "SDSS":
                r = requests.get("https://skyserver.sdss.org/dr19/SkyServerWS/SearchTools/SqlSearch", params=dict(format="csv", cmd=f"select s.plate,s.mjd,s.fiberID,s.run2d,s.instrument as instrument_name,s.z,s.snMedian,s.class from SpecObjAll s where s.ra between {ra-.0008/c} and {ra+.0008/c} and s.dec between {de-.0008} and {de+.0008}"), timeout=90)
                if not r.ok: raise RuntimeError(r.text[:200])
                d = pd.read_csv(io.StringIO(r.text), comment="#") if "No rows" not in r.text else pd.DataFrame()
            elif sv == "DESI": d = tap("https://datalab.noirlab.edu/tap/sync", f"select targetid, survey, program, healpix, z, spectype, tsnr2_lrg, 'DESI' as instrument_name from desi_dr1.zpix where mean_fiber_ra > {ra-.0005/c} and mean_fiber_ra < {ra+.0005/c} and mean_fiber_dec > {de-.0005} and mean_fiber_dec < {de+.0005}")
            d.insert(0, "service", sv); d.insert(0, "name", s.name_); d.insert(0, "source_id", s.source_id); return d
        except Exception as x: e = str(x)[:160]
    return pd.DataFrame([dict(source_id=s.source_id, name=s.name_, service=sv, instrument_name="ERROR " + e)])
SV = sys.argv[3].split(",") if len(sys.argv) > 3 else ["Gemini", "Keck", "NRAO", "SDSS", "DESI"]
with ThreadPoolExecutor(3) as p: R = pd.concat(p.map(one, [(s, v) for s in L.itertuples() for v in SV]))
R.to_csv(sys.argv[2], index=False); b = R.instrument_name.astype(str).str.startswith("ERROR"); print("errors", R[b].groupby(["service", "instrument_name"]).size().to_dict()); G = R[~b]; print(G.groupby(["name", "service", "instrument_name"], dropna=False).size().to_string()[:4500] if len(G) else "nothing")
