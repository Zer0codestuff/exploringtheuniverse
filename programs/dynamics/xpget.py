"""XP continuous spectra of the wide black hole candidates and of single giants and hot stars around them. Output bhw/xpsel.parquet, bhw/xp.parquet"""
import sys, re, requests, numpy as np, pandas as pd
sys.path[:0] = ["programs/dynamics", "."]
import bulkrows as B, xpref as X
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
P = "Spectroscopy/XpContinuousMeanSpectrum/"
if __name__ == "__main__":
    y = B.index(B.GS); f = list(dict.fromkeys(y.file[(y.lo <= t) & (y.hi >= t)].iloc[0] for t in X.T)); c = ["source_id", "phot_g_mean_mag", "bp_rp", "teff", "logg", "ebpminrp", "parallax"]
    with ProcessPoolExecutor(3) as ex: h = pd.concat([r for r in ex.map(B._go, [(B.GS, a, "phot_g_mean_mag < 13 and teff > 11000", c) for a in f])])
    h["hot"] = True; g = pd.read_parquet(X.D + "xpref.parquet"); g["hot"] = False; t = B.rows(B.GS, X.T, c, 3); print(len(h), flush=True); print(t.to_string(), flush=True); S = []
    reg = lambda s: np.asarray(s, "int64") >> 55
    for r in t.itertuples():
        k = g[reg(g.source_id) == (r.source_id >> 55)]; S.append(k.iloc[(np.abs(k.bp_rp - r.bp_rp) / .15 + np.abs(k.phot_g_mean_mag - r.phot_g_mean_mag) / 1.5 + np.abs(k.teff - r.teff) / 200).argsort()[:200].values])
    a = pd.concat(S + [h.sample(min(len(h), 150), random_state=1), t]).drop_duplicates("source_id"); a.to_parquet(X.D + "xpsel.parquet")
    H = {f"{'0123456789ab'[r >> 8]}" + "".join(str((r >> 2 * k) & 3) for k in (3, 2, 1, 0)) for r in set(reg(a.source_id))}; L = re.findall(r"(data/region=(\w+)/\S+?\.parquet)\s+(\d+)", requests.get(B.HOST + P + "_data_file_sizes.txt", timeout=120).text); w = len(L[0][1]); print(w, L[0][1], sorted(H)[:3], flush=True)
    H = {f"{'0123456789ab'[r >> 4 * 2]}" + "".join(str((r >> 2 * k) & 3) for k in range(3, -1, -1)) for r in set(reg(a.source_id))} if w == 5 else {f"{'0123456789ab'[(r >> 4)]}" + f"{(r >> 2) & 3}{r & 3}" for r in set(reg(a.source_id))}
    L = [(P, f, int(n)) for f, r, n in L if r[:w] in H]; print(len(L), "files", flush=True)
    with ThreadPoolExecutor(24) as ex: R = list(ex.map(B._foot, L))
    s = np.sort(a.source_id.values.astype("int64")); J = []
    for q in R:
        k = s[np.searchsorted(s, q[1]):np.searchsorted(s, q[2], "right")]
        if len(k): J.append((P, q[0], "source_id in (" + ",".join(map(str, k)) + ")", ["*"]))
    print(len(J), "files to read", flush=True)
    with ProcessPoolExecutor(4) as ex: d = pd.concat([r for r in ex.map(B._go, J) if r is not None and len(r)])
    d.to_parquet(X.D + "xp.parquet"); print(d.shape, d.source_id.nunique(), list(d.columns))
