"""Stars around J0111+1713 (Gaia DR4, 0.6 deg): how many have the magnitude, colour and tiny motion of B."""
import sys; sys.path.insert(0, "."); from gdr4 import tap
q = "select source_id,ra,dec,phot_g_mean_mag,bp_rp,pmra,pmdec,pmra_error,pmdec_error from gaiadr3.gaia_source where ra between 17.31 and 18.31 and dec between 16.72 and 17.72 and phot_g_mean_mag between 19.8 and 21"
for k in range(6):
    try: t = tap.tap(q); t.to_csv("data/lensing/qso/bluestars.csv", index=False); print(len(t)); break
    except Exception as e: print(str(e)[:100], flush=True)
