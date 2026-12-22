"""Eclipsing binaries within 500 pc: TESS EB (Prsa 2022) + VSX (eclipsing types, P < 40 d). -> data/planets/eb/*.parquet"""
import sys, io, requests, numpy as np, pandas as pd
sys.path.insert(0, ".")
from gdr4 import tap
O = "data/planets/eb/"
COL = """s.source_id,s.ra,s.dec,s.pmra,s.pmdec,s.parallax,s.parallax_error,s.phot_g_mean_mag AS g,s.bp_rp,s.ruwe,s.astrometric_excess_noise AS aen,s.radial_velocity AS rv,s.rv_nb_transits AS nrv,s.ipd_frac_multi_peak AS fmp"""
def viz(src, extra):
    r = requests.get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=%s&-out.max=unlimited&%s" % (src, extra), timeout=900)
    L = [x for x in r.text.splitlines() if x and not x.startswith("#")]
    d = pd.read_csv(io.StringIO("\n".join([L[0]] + L[3:])), sep="\t", dtype=str); return d
t = viz("J/ApJS/258/16/tess-ebs", "-out=TIC,RAJ2000,DEJ2000,Tmag,BJD0,Per,Morph,D1g,D2g,W1g&-oc.form=d"); print("tess", len(t), list(t.columns), flush=True); t.to_parquet(O + "tesseb.parquet")
for ty in ("EA", "EB", "EW", "E", "EC", "ED", "ESD"):
    v = viz("B/vsx/vsx", "-out=OID,Name,RAJ2000,DEJ2000,Type,max,min,Period,Epoch&-oc.form=d&max=<14.5&Type=" + ("%s*" % ty if ty != "E" else "E")); print("vsx", ty, len(v), flush=True); v.to_parquet(O + "vsx_%s.parquet" % ty)
