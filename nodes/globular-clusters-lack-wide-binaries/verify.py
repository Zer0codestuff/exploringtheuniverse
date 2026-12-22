"""Re-derive the headline numbers of this node from public Gaia DR4 data. Needs numpy, scipy, pandas, pyarrow, numba, datafusion, requests.
 default (about 20 minutes): rates from the per-star tables, then raw epochs of all 1,041 binaries and 300 random other stars are fetched again from the public bulk files and the statistic is recomputed, then the epoch velocities of 26 cluster binaries are fetched (Gaia archive) and compared with the orbits.
 --quick: tables only.  --full: every star, about one hour."""
import os, sys, numpy as np, pandas as pd
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H + "/lib"); from scipy.stats import beta
S = pd.read_csv(H + "/stars.csv.gz"); I = pd.read_csv(H + "/injections_recovered.csv.gz").merge(S[["source_id", "cluster", "sig0", "s0model", "rrh", "n_orbit", "n_mixed", "inj", "vphi", "matched", "feh", "MG0", "c0", "gen_spec", "gen_phot", "D"]], on="source_id"); DEX = np.log10(400 / .4)
rule = lambda d: ((d.T7 > 35) | ((d.To > 45) & ~(((d.P - 1).abs() < .04) | ((d.P - .5).abs() < .015)))) & (d.s2 < 2.5) & (d.A < 1.3)
def rate(m, P=(0, 99)):
    """detections, stars, expected detections for one companion per star per decade, false detections (sign flips); m(d) selects rows"""
    s, i = S[m(S)], I[m(I)]; i = i[i.P.between(*P)]; return int((s.det * s.P.between(*P)).sum()), len(s), (DEX / i.inj).sum() * len(s) / (s.inj > 0).sum(), s.flips_det.sum() / s.flips.sum() * len(s)
def ratio(a, b): g = lambda p: p / (1 - p) * b[2] / a[2]; return a[0] / a[2] / (b[0] / b[2]), g(beta.ppf(.025, a[0], b[0] + 1)), g(beta.ppf(.975, a[0] + 1, b[0]))
def show(n, r): print("   %-42s %6d stars, %4d binaries, %4.1f false expected, rate %.2f +- %.2f percent per decade of period" % (n, r[1], r[0], r[3], 100 * (r[0] - r[3]) / r[2], 100 * np.sqrt(r[0]) / r[2]))
cl, retro, mat = lambda d: d.cluster != "FIELD", lambda d: (d.cluster == "FIELD") & (d.vphi < 0), lambda d: (d.cluster == "FIELD") & (d.matched == 1); a, b, a2 = rate(retro), rate(cl), rate(mat)
print("1. rates"); show("halo giants on retrograde orbits", a); show("fast field giants matched in G and distance", a2); show("cluster giants", b); print("   field / clusters: retrograde %.1f (95 percent %.1f to %.1f)" % ratio(a, b), "| matched %.1f (%.1f to %.1f)" % ratio(a2, b))
for P in ((.3, 2.2), (2.2, 4.5), (4.5, 13)): print("   fitted period %.1f to %.1f yr: ratio %.1f (%.1f to %.1f)" % (*P, *ratio(rate(retro, P), rate(cl, P))))
B = [(-3.5, -1.9), (-1.9, -1.6), (-1.6, -1.35), (-1.35, -1.0), (-1.0, -.6), (-.6, .6)]; ex = k = 0
for lo, hi in B: z = lambda d: d.feh.between(lo, hi); x, y = rate(lambda d: retro(d) & z(d)), rate(lambda d: cl(d) & z(d)); ex += (x[0] - x[3]) / x[2] * y[2]; k += y[0] - y[3]
print("2. same metallicity: %.0f expected in clusters at the retrograde field rate, %.0f found, ratio %.1f" % (ex, k, ex / k)); low = lambda d: d.MG0.between(1.1, 3) & (d.c0 > .9); x, y = rate(lambda d: retro(d) & low(d)), rate(lambda d: cl(d) & low(d)); print("   giants below the horizontal branch: %d of %d field, %d of %d cluster, ratio %.1f (%.1f to %.1f)" % (x[0], x[1], y[0], y[1], *ratio(x, y)))
# 3. hardness and close encounters (inside twice the orbit) in 12 Gyr; 0.5 Msun companion; densities from the cluster models described in content.md
def env(d, n): sl = d.sig0 / (1 + d.rrh ** 2) ** .25; q = (1.3 * d.P ** 2) ** (1 / 3); sc = np.maximum(d.sig0, d.s0model); return 887.1 * .4 / (2 * q) / (.5 * sl ** 2), 887.1 * .4 / (2 * q) / (.5 * sc ** 2), 2 * np.pi * 4.30091e-3 * 1.8 * (2 * q / 206265) * n / (np.sqrt(6) * np.maximum(sl, 1)) * 1.0227 * 12000
D, J = S[cl(S) & (S.det == 1)], I[cl(I)]; w = DEX / J.inj * cl(S).sum() / (S[cl(S)].inj > 0).sum(); f0 = (a[0] - a[3]) / a[2]
for nm, x0, N0, cen, c in (("x > 10, N < 0.1, orbit average", 10, .1, 0, "n_orbit"), ("x > 3 even at the cluster centre, N < 0.3, orbit average", 3, .3, 1, "n_orbit"), ("the same with complete mixing", 3, .3, 1, "n_mixed")):
    (x, xc, n), (xi, xci, ni) = env(D, D[c]), env(J, J[c]); m, q = (x > x0) & (n < N0), (xi > x0) & (ni < N0)
    if cen: m &= xc > x0; q &= xci > x0
    print("3. %-58s %3d found, %5.1f expected at the field rate" % (nm, m.sum(), f0 * w[q].sum()))
for nm, g in (("spectroscopic", "gen_spec"), ("photometric", "gen_phot")): x, y = rate(lambda d: cl(d) & (d[g] == 1)), rate(lambda d: cl(d) & (d[g] == 2)); print("4. %s populations" % nm); show("first generation", x); show("second generation", y); print("   ratio %.1f (%.1f to %.1f)" % ratio(x, y))
V = pd.read_csv(H + "/velocity_rates.csv"); V = V[(V.set == "retro") & (V.fill == .5)]
for lo, hi in ((20, 146), (146, 2000)): q = V[(V.lo >= lo) & (V.hi <= hi)][["kf", "bf", "ef", "kc", "bc", "ec"]].sum(); print("5. velocity orbits of %d to %d d: field %d, clusters %d found, %.1f expected at the field rate" % (lo, hi, q.kf, q.kc, (q.kf - q.bf) / q.ef * q.ec))
print("6. field stars with cluster-like chemistry"); X = pd.read_csv(H + "/nitrogen_rich.csv"); rn = {}
for nm, x in (("nitrogen-normal field giants", X[X.rich == 0]), ("nitrogen-rich field giants", X[X.rich == 1])): k = x.inj > 0; rn[nm] = (int(x.det.sum()), len(x), DEX * (x.inj_found[k] / x.inj[k]).sum() * len(x) / k.sum(), x.flips_det.sum() / x.flips.sum() * len(x)); show(nm, rn[nm])
for nm, x in (("nitrogen-rich, [Ce/Fe] above 0.3", X[(X.rich == 1) & (X.Ce > .3)]), ("nitrogen-rich, [Ce/Fe] below 0.3", X[(X.rich == 1) & (X.Ce < .3)])): k = x.inj > 0; rn[nm] = (int(x.det.sum()), len(x), DEX * (x.inj_found[k] / x.inj[k]).sum() * len(x) / k.sum(), x.flips_det.sum() / x.flips.sum() * len(x)); show(nm, rn[nm])
r = rn["nitrogen-rich, [Ce/Fe] below 0.3"]; g2 = rate(lambda d: cl(d) & (d.gen_spec == 2)); nn = rn["nitrogen-normal field giants"]; print("   without the cerium-rich stars: %.1f expected at the cluster rate, %.1f at the second-generation rate, %.1f at the rate of the normal giants, %d found" % ((b[0] - b[3]) / b[2] * r[2], g2[0] / g2[2] * r[2], (nn[0] - nn[3]) / nn[2] * r[2], r[0]))
t = rate(lambda d: (d.cluster == "FIELD") & (d.vphi > 150) & (d.feh > -1)); G = np.random.default_rng(1); m = lambda x: (G.gamma(x[0] + .5, 1, 200000) - x[3]) / x[2]; rc = m(b); q = 1 - (m(a) - rc) / (m(t) - rc); show("thick-disc giants", t); print("   cluster-like share of the retrograde halo with the thick disc as reference: %.2f, below %.2f at 95 percent" % (np.median(q), np.quantile(q, .95)))
if "--quick" in sys.argv: sys.exit()
if __name__ == "__main__":
    import wb; q = S if "--full" in sys.argv else pd.concat([S[S.det == 1], S[S.det == 0].sample(300, random_state=1)]); E = wb.fetch(q.source_id, H + "/cache", int(os.environ.get("NPROC", 3))); N = dict(list(pd.read_csv(H + "/neighbours.csv.gz").groupby("source_id"))); R = []
    for t in q.itertuples():
        if t.source_id not in E: continue
        g = E[t.source_id]; R.append(dict(source_id=t.source_id, **wb.test(g[~wb.mask(g, N.get(t.source_id))], t.D)))
    R = pd.DataFrame(R).merge(q[["source_id", "det", "T7", "To"]], on="source_id", suffixes=("", "_tab")); R["now"] = rule(R)
    print("7. raw epochs again: %d stars; binaries confirmed %d of %d, other stars that turn into binaries %d of %d, largest change of T7 or To %.2f" % (len(R), (R.now & (R.det == 1)).sum(), (R.det == 1).sum(), (R.now & (R.det == 0)).sum(), (R.det == 0).sum(), max((R["T7"] - R["T7_tab"]).abs().max(), (R["To"] - R["To_tab"]).abs().max())))
    # 8. radial velocities: the orbit fitted to the sky motion alone predicts the velocity curve; only the sign is free
    V = pd.read_csv(H + "/velocity_test.csv"); V = V if "--full" in sys.argv else V[V.cluster != "FIELD"]; E = wb.fetch(V.source_id, H + "/cache", int(os.environ.get("NPROC", 3))); C = []
    for t in V.itertuples(): g = E[t.source_id]; C.append(dict(cluster=t.cluster, **(wb.check(t.source_id, g[~wb.mask(g, N.get(t.source_id))], t.D, t.P0, H + "/cache") or {})))
    C = pd.DataFrame(C).dropna(subset=["s"]); C["ok"] = C.s.abs().between(.6, 1.4) & (C.c0 > C.cfix)
    for n, m in (("cluster", C.cluster != "FIELD"), ("field", C.cluster == "FIELD")):
        if m.any(): print("8. velocities of %s binaries: %d of %d follow the predicted curve, amplitude ratios %.2f to %.2f" % (n, C[m].ok.sum(), m.sum(), C[m & C.ok].s.abs().min(), C[m & C.ok].s.abs().max()))
