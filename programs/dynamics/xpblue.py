"""Hidden hot companion test: XP coefficients of a giant = non-negative mix of single giants + a hot star of similar reddening. Weight of the hot star = its fraction of the G light. Null: other giants; injections: giants + hot star."""
import sys, numpy as np, pandas as pd
from scipy.optimize import nnls
sys.path[:0] = ["programs/dynamics", "."]
import xpref as X
s = pd.read_parquet(X.D + "xpsel.parquet"); d = pd.read_parquet(X.D + "xp.parquet").merge(s, on="source_id"); d = d[d.phot_g_mean_mag.notna()].reset_index(drop=True); V = lambda c: np.vstack(d[c].values).astype(float)
C = np.hstack([V("bp_coefficients"), V("rp_coefficients")]); S = np.hstack([V("bp_coefficient_errors"), V("rp_coefficient_errors")]); fl = 10 ** (-.4 * (d.phot_g_mean_mag.values - 10)); C /= fl[:, None]; S /= fl[:, None]; hot = d.hot.fillna(False).astype(bool).values & (d.teff > 11000).values; T = d.source_id.isin(X.T).values; ref = ~hot & ~T; sc = np.abs(C[ref]).max(0)
nb, nr = V("bp_coefficients").shape[1], V("rp_coefficients").shape[1]; peak = np.r_[np.full(nb, np.median(C[ref][:, 0])), np.full(nr, np.median(C[ref][:, nb]))]


def fit(y, sy, i, nref=40, kh=8, sys_=.002):
    j = np.where(ref & (d.source_id != d.source_id[i]))[0]; w = 1 / np.hypot(sy, sys_ * np.abs(peak)); r = ((C[j] - y) * w) ** 2; q = np.abs(d.bp_rp[j] - d.bp_rp[i]) / .1 + np.abs(d.teff[j] - d.teff[i]) / 150; j = j[np.argsort(q.values)[:nref]]; h = np.where(hot)[0]; h = h[np.argsort(np.abs(d.ebpminrp[h] - d.ebpminrp[i]).values)[:kh]]
    A = np.vstack([C[j], C[h]]).T * w[:, None]; x, r1 = nnls(A, y * w); _, r0 = nnls(A[:, :len(j)], y * w); return x[len(j):].sum(), r0 ** 2 - r1 ** 2, r1 ** 2, d.teff[h].median()


rng = np.random.default_rng(1)
for t in X.T:
    i = np.where(d.source_id == t)[0]
    if not len(i): print(t, "no spectrum"); continue
    i = i[0]; b = fit(C[i], S[i], i); n = np.where(ref)[0]; q = np.abs(d.bp_rp[n] - d.bp_rp[i]) / .15 + np.abs(d.phot_g_mean_mag[n] - d.phot_g_mean_mag[i]) / 1.5 + np.abs(d.teff[n] - d.teff[i]) / 200; n = n[np.argsort(q.values)[:80]]; N = np.array([fit(C[k], S[k], k)[:3] for k in n]); hh = np.where(hot)[0]; I = {}
    for f in (.02, .05, .1): I[f] = np.median([fit((1 - f) * C[k] + f * C[rng.choice(hh[np.argsort(np.abs(d.ebpminrp[hh] - d.ebpminrp[k]).values)[8:30]])], S[k], k)[0] for k in n[:30]])
    print(t, "G %.1f bprp %.2f Teff %.0f | hot fraction %.3f dchi2 %.0f chi2 %.0f | null frac 50/90/97%% %s dchi2 %s chi2 %s | injected %s" % (d.phot_g_mean_mag[i], d.bp_rp[i], d.teff[i], b[0], b[1], b[2], np.percentile(N[:, 0], [50, 90, 97]).round(3), np.percentile(N[:, 1], [50, 90, 97]).round(0), np.percentile(N[:, 2], [50, 90]).round(0), {k: round(v, 3) for k, v in I.items()}), flush=True)
