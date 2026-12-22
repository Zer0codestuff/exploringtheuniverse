"""Re-derive the headline numbers of this node from public Gaia DR4 data. Needs numpy, scipy, pandas, pyarrow, numba, datafusion, requests.
 default (about 20 minutes): rates from the per-star tables, then raw epochs of all 645 binaries and 300 random other stars are fetched again from the public bulk files and the statistic is recomputed, then the epoch velocities of 26 cluster binaries are fetched (Gaia archive) and compared with the orbits.
 --quick: tables only.  --full: every star, about one hour."""
import os, sys, numpy as np, pandas as pd
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H + "/lib"); from scipy.stats import beta
S = pd.read_csv(H + "/stars.csv.gz"); I = pd.read_csv(H + "/injections_recovered.csv.gz").merge(S[["source_id", "cluster", "sig0", "rrh", "lrhoh", "inj"]], on="source_id"); DEX = np.log10(400 / .4)
rule = lambda d: ((d.T7 > 35) | ((d.To > 45) & ~(((d.P - 1).abs() < .04) | ((d.P - .5).abs() < .015)))) & (d.s2 < 2.5) & (d.A < 1.3)
def rate(s, i): k = int(s.det.sum()); return k, len(s), (DEX / i.inj).sum() * len(s) / (s.inj > 0).sum(), s.flips_det.sum() / s.flips.sum() * len(s)
def ratio(a, b): g = lambda p: p / (1 - p) * b[2] / a[2]; return a[0] / a[2] / (b[0] / b[2]), g(beta.ppf(.025, a[0], b[0] + 1)), g(beta.ppf(.975, a[0] + 1, b[0]))
f, c = S.cluster == "FIELD", S.cluster != "FIELD"; fi, ci = I.cluster == "FIELD", I.cluster != "FIELD"; a, b = rate(S[f], I[fi]), rate(S[c], I[ci])
for n, r in (("halo field giants", a), ("cluster giants", b)): print("1. %-18s %6d stars, %4d binaries, %.1f false expected, rate %.2f +- %.2f percent per decade of period" % (n, r[1], r[0], r[3], 100 * (r[0] - r[3]) / r[2], 100 * np.sqrt(r[0]) / r[2]))
print("   field / clusters = %.1f, 95 percent interval %.1f to %.1f" % ratio(a, b))
# 2. hardness and number of close encounters at the present place (0.5 Msun companion, Plummer cluster)
def env(d):
    sl = d.sig0 / (1 + d.rrh ** 2) ** .25; x = (1.3 * d.P ** 2) ** (1 / 3); rho = 10 ** d.lrhoh * 4.44 * (1 + d.rrh ** 2) ** -2.5
    return 887.1 * .4 / (2 * x) / (.5 * sl ** 2), 2 * np.pi * 4.30091e-3 * 1.8 * (2 * x / 206265) * (rho / .5) / (np.sqrt(6) * sl) * 1.0227 * 12000
D, J = S[c & (S.det == 1)], I[ci]; w = DEX / J.inj * c.sum() / (S[c].inj > 0).sum(); (x, n), (xi, ni) = env(D), env(J); f0 = a[0] / a[2]
print("2. hard (x > 10) and fewer than 0.1 close encounters in 12 Gyr: %d found, %.0f expected at the field rate" % (((x > 10) & (n < .1)).sum(), f0 * w[(xi > 10) & (ni < .1)].sum()))
if "--quick" in sys.argv: sys.exit()
if __name__ == "__main__":
    import wb; q = S if "--full" in sys.argv else pd.concat([S[S.det == 1], S[S.det == 0].sample(300, random_state=1)]); E = wb.fetch(q.source_id, H + "/cache", int(os.environ.get("NPROC", 3))); N = dict(list(pd.read_csv(H + "/neighbours.csv.gz").groupby("source_id"))); R = []
    for t in q.itertuples():
        if t.source_id not in E: continue
        g = E[t.source_id]; R.append(dict(source_id=t.source_id, **wb.test(g[~wb.mask(g, N.get(t.source_id))], t.D)))
    R = pd.DataFrame(R).merge(q[["source_id", "det", "T7", "To"]], on="source_id", suffixes=("", "_tab")); R["now"] = rule(R)
    print("3. raw epochs again: %d stars; binaries confirmed %d of %d, other stars that turn into binaries %d of %d, largest change of T7 or To %.2f" % (len(R), (R.now & (R.det == 1)).sum(), (R.det == 1).sum(), (R.now & (R.det == 0)).sum(), (R.det == 0).sum(), max((R["T7"] - R["T7_tab"]).abs().max(), (R["To"] - R["To_tab"]).abs().max())))
    # 4. radial velocities: the orbit fitted to the sky motion alone predicts the velocity curve; only the sign is free
    V = pd.read_csv(H + "/velocity_test.csv"); V = V if "--full" in sys.argv else V[V.cluster != "FIELD"]; E = wb.fetch(V.source_id, H + "/cache", int(os.environ.get("NPROC", 3))); C = []
    for t in V.itertuples(): g = E[t.source_id]; C.append(dict(cluster=t.cluster, **(wb.check(t.source_id, g[~wb.mask(g, N.get(t.source_id))], t.D, t.P0, H + "/cache") or {})))
    C = pd.DataFrame(C).dropna(subset=["s"]); C["ok"] = C.s.abs().between(.6, 1.4) & (C.c0 > C.cfix)
    for n, m in (("cluster", C.cluster != "FIELD"), ("field", C.cluster == "FIELD")):
        if m.any(): print("4. velocities of %s binaries: %d of %d follow the predicted curve, amplitude ratios %.2f to %.2f" % (n, C[m].ok.sum(), m.sum(), C[m & C.ok].s.abs().min(), C[m & C.ok].s.abs().max()))
