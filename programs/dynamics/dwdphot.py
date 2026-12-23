"""Goal F masses: photometry of the pairs from the far ultraviolet to W2 and published spectral types -> data/dynamics/dwd/phot_<name>.parquet. dwdphot.py [list.parquet name]"""
import sys, io, requests, numpy as np, pandas as pd; sys.path[:0] = [".", "programs/dynamics", "nodes/light-test-dark-companions-dr4/lib"]
from gdr4 import tap; import irsa; D = "data/dynamics/dwd/"
f, name = (sys.argv + [D + "pairs_ipd.parquet", "main"])[1:3] if len(sys.argv) > 2 else (D + "pairs_ipd.parquet", "main")
o = pd.read_parquet(f); ids = ",".join(map(str, o.source_id)); g = tap.tap(f"select source_id, ra, dec, pmra, pmdec, phot_g_mean_mag as G, phot_bp_mean_mag as BP, phot_rp_mean_mag as RP from gaiadr4.gaia_source where source_id in ({ids})"); g.columns = [c if c in ("source_id", "ra", "dec", "pmra", "pmdec") else c.upper() for c in g]
a = tap.tap(f"select source_id, pmra, pmdec from gaiadr4.all_source_astrometry where source_id in ({ids})").set_index("source_id"); g["pmra"] = g.pmra.fillna(g.source_id.map(a.pmra)); g["pmdec"] = g.pmdec.fillna(g.source_id.map(a.pmdec)); g = g.set_index("source_id", drop=False)
for c, t in (("u_sdss g_sdss r_sdss i_sdss z_sdss", "gaiadr3.synthetic_photometry_gspc"),):
    q = tap.tap(f"select source_id, {', '.join(x + '_mag' for x in c.split())}, u_sdss_flux / u_sdss_flux_error as u_snr, c_star from {t} where source_id in ({ids})").set_index("source_id"); print(t, len(q))
    for x in c.split(): g["xp_" + x[0]] = q[x + "_mag"]
    g["u_snr"] = q.u_snr
q = tap.tap(f"select b.source_id, p.g_mean_psf_mag as m_g, p.r_mean_psf_mag as m_r, p.i_mean_psf_mag as m_i, p.z_mean_psf_mag as m_z, p.y_mean_psf_mag as m_y from gaiadr3.panstarrs1_best_neighbour b join gaiadr2.panstarrs1_original_valid p on p.obj_id = b.original_ext_source_id where b.source_id in ({ids})").drop_duplicates("source_id").set_index("source_id"); print("PS1", len(q))
for x in "grizy": g["ps_" + x] = q["m_" + x]
R = []
for r in g.itertuples():      # GALEX: 5 arcsec around the 2007 position
    dec = r.dec - 10.5 * r.pmdec / 3.6e6; ra = r.ra - 10.5 * r.pmra / 3.6e6 / np.cos(np.radians(r.dec))
    try: z = tap.tap(f"select fuvmag, e_fuvmag, nuvmag, e_nuvmag, nafl, fafl, raj2000, dej2000 from external.galex_ais where 1 = contains(point('ICRS', raj2000, dej2000), circle('ICRS', {ra:.6f}, {dec:.6f}, 0.0014))")
    except Exception as e: print("galex", r.source_id, repr(e)[-90:]); continue
    if len(z): R.append(dict(source_id=r.source_id, FUV=z.fuvmag.median(), NUV=z.nuvmag.median(), e_nuv=z.e_nuvmag.min(), e_fuv=z.e_fuvmag.min(), nafl=z.nafl.min()))
g = g.join(pd.DataFrame(R).set_index("source_id")) if R else g; print("GALEX", len(R))
for tb, c, y in (("fp_psc", "p.j_m, p.j_cmsig, p.h_m, p.h_cmsig, p.k_m, p.k_cmsig", 17.5), ("catwise_2020", "p.w1mpro_pm, p.w1sigmpro_pm, p.w2mpro_pm, p.w2sigmpro_pm", 1.)): q = irsa.query(g.reset_index(drop=True), tb, c, y); g = g.join(q[[x for x in q if x.endswith(("_m", "sig", "pm"))]]); print(tb, len(q))
for cat, cols in (("J/MNRAS/508/3877/maincat", "GaiaEDR3 TeffH loggH TeffHe loggHe Pwd"), ("J/A+A/682/A5/catalog", "GaiaDR3 SpType"), ("J/ApJ/898/84/table3", "*"), ("B/wd/catalog", "*")):
    try:
        for i in range(3): r = requests.post("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv", data={"-source": cat, "-out.max": "3", "-out": cols.split()}, timeout=60); print(cat, r.status_code, [l for l in r.text.split("\n") if l and l[0] != "#"][:5]); break
    except Exception as e: print(cat, repr(e)[:80])
g.reset_index(drop=True).to_parquet(D + f"phot_{name}.parquet"); print(g.notna().sum().to_dict())
