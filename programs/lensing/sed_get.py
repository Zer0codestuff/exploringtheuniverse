"""Catalogue photometry for SED fits: sed_get.py source_id ... -> data/sed/<id>.json. Gaia DR4 G BP RP and XP sampled spectrum, 2MASS + AllWISE + CatWISE (IRSA TAP), Pan-STARRS DR2 means (MAST), SkyMapper DR4 (TAP), GALEX (MAST). Matches 1.5 arcsec (AllWISE, GALEX 3) at the position moved to the epoch of each survey."""
import sys, os, io, json, requests, numpy as np, pandas as pd, zipfile; sys.path[:0] = ["."]
from gdr4 import tap
T = 90
def irsa(tab, cols, ra, de, r):
    x = requests.get("https://irsa.ipac.caltech.edu/TAP/sync", params=dict(QUERY=f"SELECT {cols} FROM {tab} WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{de},{r/3600}))=1", FORMAT="csv"), timeout=T); return pd.read_csv(io.StringIO(x.text)).to_dict("records")
def one(s):
    g = tap.tap(f"SELECT * FROM gaiadr4.gaia_source WHERE source_id={s}").iloc[0]; o = {"gaia": {k: (float(g[k]) if pd.notna(g[k]) else None) for k in g.index if k in ("ra", "dec", "l", "b", "parallax", "parallax_error", "pmra", "pmdec", "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "phot_g_mean_flux_over_error", "phot_bp_mean_flux_over_error", "phot_rp_mean_flux_over_error", "phot_bp_rp_excess_factor", "ruwe")}}
    at = lambda y: (g.ra + g.pmra * (y - 2017.5) / 3.6e6 / np.cos(np.radians(g.dec)), g.dec + g.pmdec * (y - 2017.5) / 3.6e6)
    def tr(k, f):
        try: o[k] = f()
        except Exception as e: o[k] = {"error": repr(e)[:200]}
    tr("tmass", lambda: irsa("fp_psc", "ra,dec,j_m,j_cmsig,h_m,h_cmsig,k_m,k_cmsig,ph_qual,rd_flg,bl_flg,cc_flg", *at(2000.), 1.5))
    tr("allwise", lambda: irsa("allwise_p3as_psd", "ra,dec,w1mpro,w1sigmpro,w2mpro,w2sigmpro,w3mpro,w3sigmpro,w1snr,cc_flags,ext_flg,nb,w1rchi2", *at(2010.5), 3.))
    tr("catwise", lambda: irsa("catwise_2020", "ra,dec,w1mpro,w1sigmpro,w2mpro,w2sigmpro,cc_flags,ab_flags", *at(2014.5), 3.))
    tr("ps1", lambda: requests.get("https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.json", params=dict(ra=at(2012)[0], dec=at(2012)[1], radius=1.5 / 3600, columns="[objID,raMean,decMean,nDetections,gMeanPSFMag,gMeanPSFMagErr,rMeanPSFMag,rMeanPSFMagErr,iMeanPSFMag,iMeanPSFMagErr,zMeanPSFMag,zMeanPSFMagErr,yMeanPSFMag,yMeanPSFMagErr]"), timeout=T).json()["data"] if g.dec > -30 else [])
    tr("skymapper", lambda: pd.read_csv(io.StringIO(requests.get("https://api.skymapper.nci.org.au/public/tap/sync", params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=f"SELECT object_id,raj2000,dej2000,flags,u_psf,e_u_psf,v_psf,e_v_psf,g_psf,e_g_psf,r_psf,e_r_psf,i_psf,e_i_psf,z_psf,e_z_psf FROM dr4.master WHERE 1=CONTAINS(POINT('ICRS',raj2000,dej2000),CIRCLE('ICRS',{at(2017.)[0]},{at(2017.)[1]},{1.5/3600}))"), timeout=T).text)).to_dict("records"))
    tr("galex", lambda: (lambda j: [dict(zip([f["name"] for f in j["fields"]], r)) for r in j["data"]])(requests.get("https://mast.stsci.edu/api/v0/invoke", params=dict(request=json.dumps(dict(service="Mast.Galex.Catalog", format="json", params=dict(ra=g.ra, dec=g.dec, radius=3 / 3600)))), timeout=T).json()))
    def xp():
        r = requests.post("https://gea.esac.esa.int/data-server/data", data=dict(ID=str(s), RETRIEVAL_TYPE="XP_SAMPLED", DATA_STRUCTURE="INDIVIDUAL", FORMAT="csv", RELEASE="Gaia DR4", USE_ZIP_ALWAYS="true"), timeout=300); z = zipfile.ZipFile(io.BytesIO(r.content)); d = pd.read_csv(io.BytesIO(z.read(z.namelist()[0]))); return {c: d[c].tolist() for c in d.columns if c in ("wavelength", "flux", "flux_error")} | {"names": z.namelist(), "cols": d.columns.tolist()}
    tr("xp", xp); json.dump(o, open(f"data/sed/{s}.json", "w"), default=str); print(s, "G %.2f" % g.phot_g_mean_mag, {k: (len(v) if isinstance(v, list) else (v.get("error") or len(v.get("wavelength", [])))) for k, v in o.items() if k != "gaia"}, flush=True)
if __name__ == "__main__":
    for s in sys.argv[1:]: one(int(s))
