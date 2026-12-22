"""Eclipsing binaries within 500 pc: Gaia DR4 table + TESS EB (Prsa 2022) + VSX (eclipsing types, P < 40 d). -> data/planets/eb/*.parquet"""
import sys, io, requests, numpy as np, pandas as pd
sys.path.insert(0, ".")
from gdr4 import tap
O = "data/planets/eb/"
COL = """s.source_id,s.ra,s.dec,s.pmra,s.pmdec,s.parallax,s.parallax_error,s.phot_g_mean_mag AS g,s.bp_rp,s.ruwe,s.astrometric_excess_noise AS aen,s.radial_velocity AS rv,s.rv_nb_transits AS nrv,s.ipd_frac_multi_peak AS fmp"""
def viz(src, extra):
    r = requests.get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=%s&-out.max=unlimited&%s" % (src, extra), timeout=900)
    L = [x for x in r.text.splitlines() if x and not x.startswith("#")]
    d = pd.read_csv(io.StringIO("\n".join([L[0]] + L[3:])), sep="\t", dtype=str); return d
Q = "select %s,e.frequency,e.sample_classification AS cls,e.model_type,e.derived_primary_ecl_depth AS d1,e.derived_secondary_ecl_depth AS d2,e.derived_primary_ecl_duration AS w1,e.derived_primary_ecl_phase AS p1,e.derived_secondary_ecl_phase AS p2,e.global_ranking,e.reference_time AS t0 from gaiadr4.vari_eclipsing_binary e join gaiadr4.gaia_source s on s.source_id=e.source_id where s.parallax>2 and s.parallax>10*s.parallax_error and s.source_id between %d and %d"
from concurrent.futures import ThreadPoolExecutor
N = 192; W = 12 * 4 ** 12 * 2 ** 35 // N
def part(i):
    for k in range(4):
        try: return tap.tap_async(Q % (COL, i * W, (i + 1) * W - 1))
        except Exception as e: err = e
    raise err
with ThreadPoolExecutor(6) as ex: g = pd.concat([x for x in ex.map(part, range(N)) if len(x)], ignore_index=True)
g.to_parquet(O + "gaia500.parquet"); print("gaia", len(g), flush=True)
