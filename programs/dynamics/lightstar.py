"""Light test star by star for the named heavy companions: excess against the nearest 40 quiet stars in colour, M_G and extinction, and the family likelihoods of both versions"""
import os, sys, subprocess, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]
import lightget as LG, wise, lightfam as F, joblib; from gdr4 import tap; from tiorb import m2dark
S = {6706374111666408960: ("HD 165353", 1.03, 1.40), 5814431415723089792: ("TYC 9275-2251-1", None, 1.18), 0: None}
def star(ids, M1, m2, cap=.035):
    s = ",".join(map(str, ids)); d = tap.tap(f"select source_id, ra, dec, pmra, pmdec, parallax from gaiadr4.all_source_astrometry where source_id in ({s})", "ls"); x = LG.ap(ids); d = d.merge(x, on="source_id").merge(wise.both(d), on="source_id", how="left").set_index("source_id").loc[ids].reset_index(); d["plx"] = d.parallax; d["M1"] = M1; d["m2"] = m2; d["A"] = [m / (m + h)**(2 / 3) for m, h in zip(m2, M1)]; d["sA"] = cap * d.A
    q = pd.read_parquet(F.O + "quiet.parquet"); q = q[q.azero_gspphot.notna()]; m, e = F.clean(q); C = m[:, :1] - m[:, 3:]; X = lambda m, p, a: np.c_[(m[:, 1] - m[:, 2] - .42 * a) / .03, (m[:, 0] + 5 * np.log10(p) - 10 - .83 * a) / .25, a / .15]; T = X(m, q.parallax.values, q.azero_gspphot.clip(0).values); mm, ee = F.clean(d); mm2 = mm.copy()
    for k, b in enumerate(F.BN): mm2[:, 3 + k] = d[b]      # all photometry, flags ignored, shown for bright stars
    H = X(mm, d.plx.values, d.azero_gspphot.fillna(0).clip(0).values); r = []
    for i in range(len(d)):
        D = np.sqrt(((T - H[i])**2).sum(1)); j = np.argsort(D)[:60]; B = np.c_[np.ones(60), T[j] - H[i]]; o = []
        for k in range(5): g = np.isfinite(C[j, k]); c = np.linalg.lstsq(B[g], C[j, k][g], rcond=None)[0]; z = C[j, k][g] - B[g] @ c; w = np.abs(z) < 3 * 1.48 * np.median(np.abs(z)); c = np.linalg.lstsq(B[g][w], C[j, k][g][w], rcond=None)[0]; z = (C[j, k][g] - B[g] @ c)[w]; o += [mm2[i, 0] - mm2[i, 3 + k] - c[0], z.std()]
        r.append([D[j].max()] + o)
    r = pd.DataFrame(r, columns=["far"] + [a + b for b in ("J", "H", "K", "W1", "W2") for a in ("x", "s")]); return d, r
if __name__ == "__main__":
    pass
