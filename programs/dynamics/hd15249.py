"""HD 15249 = Gaia DR4 4633684295458208128: joint orbit from raw Gaia transits, Gaia epoch velocities and Hipparcos (positions and proper motion at 1991.25)."""
import sys, numpy as np, pandas as pd
sys.path[:0] = ["programs/dynamics", "."]
import joint as J; from gdr4 import epochs as E
S = 4633684295458208128
def hip(sig=(1., 1.2)):  # HIP2 position (rad catalogue, J1991.25) relative to the DR4 reference direction; proper motion from Brandt's calibrated composite (HGCA)
    r = pd.read_parquet(f"{J.C.RAW}/{S}.parquet"); ra0, de0 = float(r.ra0.iloc[0]), float(r.dec0.iloc[0]); d2r = np.pi / 180; x = (35.35472441 - ra0) * np.cos(de0 * d2r) * 3.6e6; y = (-77.64551595 - de0) * 3.6e6; T = 1991.25 - 2017.5
    return np.array([[0, T, 0, x, sig[0]], [0, T, 1, y, sig[0]], [1, T, 0, 81.897, .70 * sig[1]], [1, T, 1, 67.842, .768 * sig[1]]])
if __name__ == "__main__":
    rv = J.rvget(E.fetch([S], "EPOCH_PARAMETERS_RVS_SINGLE")[S]); print(hip())
    X0 = ()
    for nm, h, v in (("Gaia astrometry only", J.NOH, tuple(x[:0] for x in rv)), ("Gaia astrometry + RV", J.NOH, rv), ("+ Hipparcos", hip(), rv), ("+ Hipparcos, no RV", hip(), tuple(x[:0] for x in rv))):
        o, H = J.fit(S, 13.3, 1.08, v, H_=h, ns=4000, extra=X0); X0 = H[np.argsort(abs(np.exp(H[:, 0]) - 40))[:40:10], :12] if nm.endswith('RV') and len(h) == 0 else X0; np.savez("data/dynamics/hd15249_%s.npz" % "".join(c for c in nm if c.isalnum()), H=H[::4])
        print(nm, "lnL %.1f" % o["lnL"], *("%s %.2f [%.2f, %.2f]" % (k, o[k], o[k + "_lo"], o[k + "_hi"]) for k in ("P", "e", "inc", "f", "K", "A", "A1", "m2", "plx", "rvj")), "m2 dark %.2f [%.2f" % (o["m2d"], o["m2d_lo"]), flush=True)
