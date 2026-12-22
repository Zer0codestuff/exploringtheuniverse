"""Second, looser selection of channel A. Reason: tier 1 keeps only 5 of the 40 DR4 microlensing-table events with G < 16 and an Einstein radius above 5 sigma (known_eff.py), because real errors in crowded fields are larger than in the injections.
Every chi2 gain is divided by the reduced chi2 of the lens fit (never below 1), and the limits on the reduced chi2 are wider. Limits chosen 2026-12-22 from the table events and the number of mirror lenses, before looking at any single real star. final2.py then applies the unchanged rule of final_a.py."""
import numpy as np, cuts_a
C = [(4, 5, 3, 60, 60, 20, 2, -15), (8, 8, 2, 60, 40, 15, 2, -10)]
def feats(J, s):
    f = cuts_a.feats(J, s); f["ea"] = np.maximum(f.rast, 1); f["ep"] = np.maximum(f.rphot, 1); f["frac"] = J[s + "_c0"] / J[s + "_cp"]; f["pho"] = f.dphot / f.ep; f["ast"] = f.d5 / f.ea; f["a9"] = f.d9 / f.ea; f["ks"] = np.minimum(f.dk, f.dk * f.ek / .3); return f
def tier2(f):
    k = np.zeros(len(f), bool)
    for r1, r2, nev, pho, ast, a9, frac, dast in C: k |= ((f.pho > pho) & (f.ast > ast) & (f.a9 > a9) & (f.rast < r1) & (f.rphot < r2) & (f.nev >= nev) & (f.frac > frac) & (f.dast / f.ea > dast)).values
    return k & ((f.ks < 3) & (f.ek < .25) & (f.tE > .03) & (f.u0 < 6) & (f.M > .03) & (f.M < 300) & (f.mu > .3) & (f.mu < 100) & f.best).values
def tier3(J, s):
    """Selection for channel C (chan_c.py), frozen 2026-12-22 15:10 on the table events (26 of 40 with theta_E S/N > 5 pass) and on real and mirror counts of 55 files. The sign is decided by the light curve alone, an orbit may be better by up to 20 (final_a.py repeats that test with visit noise)."""
    f = feats(J, s); o = "m" if s == "p" else "p"; b = ~(J[s + "_cp"] > J[o + "_cp"])
    return ((f.pho > 40) & (f.frac > 1.8) & (f.ast > 30) & (f.a9 > 0) & (f.dast / f.ea > -20) & (f.rast < 8) & (f.rphot < 8) & (f.nev >= 2) & (f.ks < 3) & (f.ek < .25) & (f.tE > .03) & (f.u0 < 6) & (f.M > .03) & (f.M < 300) & (f.mu > .3) & (f.mu < 100) & b).values
