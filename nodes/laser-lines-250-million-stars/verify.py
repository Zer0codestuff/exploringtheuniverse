#!/usr/bin/env python3
"""Checks this node from public data (about 20 minutes, 3 GB of download, 5 GB of memory). The full search reads 1.77 TB; its list of lines is shipped in lines.csv.gz. This script
1 repeats the search on 4 random Gaia files and compares every line, bright and dark, with the list;  2 puts artificial laser lines into real spectra and counts the recovered ones;
3 reads the spectra of all stars with a line left at the end again;  4 derives the power limits again for the stars of the random files;  5 repeats counts and classes from the list;
6 reads the single visits of the two unexplained lines and the GALAH spectrum of the first one;  7 measures the calcium velocity of 12 random stars of calcium_velocities.csv again. Option: --files n, --figure"""
import os, sys, io, time, numpy as np, pandas as pd, requests
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H + "/lib")
import spec as L, natural as N, power as P, remote as RR, visits as V, calcium as CV
Q = np.load(H + "/lib/basis.npz")["Q"]; F = pd.read_csv(H + "/files.csv.gz"); D = pd.read_csv(H + "/lines.csv.gz"); BAD = []; FIG2 = {}
nf = int(sys.argv[sys.argv.index("--files") + 1]) if "--files" in sys.argv else 4; rng = np.random.default_rng(int(time.time()) if "--random" in sys.argv else 7)
def check(name, ok, txt=""): print(("ok    " if ok else "FAIL  ") + name, txt, flush=True); BAD.append(name) if not ok else None
def rule(S, nccd, cont, sg):
    """rule L1 for peaks (sg = 1) or dips (-1): star index and bin"""
    o = L.peaks(S, 4.5, sg); i, j = o[:, 0], o[:, 1]; k = (sg * S[1, i, j] >= 7) & (sg * S[1, i, j] > sg * S[0, i, j]) & (sg * S[1, i, j] > sg * S[3, i, j]) & (nccd[i] >= 12) & ~cont[i]; return i[k], j[k]

print("1. The search on random files"); G = F[F.spectra > 15000]; pick = G.iloc[rng.choice(len(G), nf, replace=False)]; got, inj, stars = [], [], []
for x in pick.itertuples():
    buf = RR.rng(RR.CDN + x.key, 0, x.size); n0 = 0
    for m, f, e, n in L.groups(buf):
        nc = m.combined_ccds.values; ct = m.is_contaminated.values.astype(bool); r, w, ok, mod, c, sn, err = L.residual(f, e, n, nc, Q); S, _ = L.stat(r, w); n0 += len(m)
        for sg in (1, -1): i, j = rule(S, nc, ct, sg); got.append(pd.DataFrame(dict(file=x.file, source_id=m.source_id.values[i], bin=j, sgn=sg, S=S[1, i, j])))
        stars.append(pd.DataFrame(dict(source_id=m.source_id.values, nccd=nc, use=(nc >= 12) & ~ct & (sn > 0))))
        if len(inj) < 5:                                                              # artificial lines in the first 5 blocks of 5000 spectra
            ns = len(f); s0 = rng.choice([10, 12, 15], ns); c0 = rng.uniform(20, 940, ns); g = np.exp(-.5 * ((np.arange(961) - c0[:, None]) / (3 / 2.3548)) ** 2).astype(np.float32)
            with np.errstate(all="ignore"): den = np.sqrt(np.nansum(g * g / e ** 2, 1)); a = np.where(den > 0, s0 / den, 0).astype(np.float32)
            r, w, *_ = L.residual(f + a[:, None] * g, e, n, nc, Q); S, _ = L.stat(r, w); J = np.clip(np.rint(c0).astype(int), 2, 958)[:, None] + np.arange(-2, 3); i = np.arange(ns); b = J[i, S[1][i[:, None], J].argmax(1)]
            inj.append(pd.DataFrame(dict(s0=s0, ok=(S[1, i, b] >= 7) & (S[1, i, b] > S[0, i, b]) & (S[1, i, b] > S[3, i, b])))[(nc >= 12) & (den > 0)])
    print("  ", x.file, n0, "spectra", flush=True); BAD.append("spectra") if n0 != x.spectra else None; del buf
got = pd.concat(got); ref = D[D.file.isin(pick.file)]; j = got.merge(ref, on=["source_id", "bin", "sgn"], how="outer", indicator=True); same = (j._merge == "both").sum()
check("same lines as in the list", same >= .98 * len(j), f"{same} of {len(j)} lines ({(got.sgn > 0).sum()} bright, {(got.sgn < 0).sum()} dark) appear in both; largest difference in S {(j.S - j.S1).abs().max():.3f}")
print("2. Artificial lasers"); r = pd.concat(inj).groupby("s0").ok.agg(["mean", "size"]); print(r.round(3).to_string()); check("recovery", r["mean"][10] > .68 and r["mean"][12] > .86 and r["mean"][15] > .92)

print("3. Stars of the lines left at the end"); C = pd.read_csv(H + "/survivors.csv"); o = []
for (key, size, rg), g in C.groupby(["key", "size", "rg"]):
    f, p = RR.footer(RR.CDN + key, size); cols = ["source_id", "flux", "flux_error", "index", "combined_ccd_in_index", "combined_ccds"]
    for a, b in RR.spans(p.metadata, cols, [rg]): f.add(a, RR.rng(RR.CDN + key, a, b))
    T = p.read_row_group(rg, columns=cols); f.seg = []; k = np.isin(T["source_id"].to_numpy(), g.source_id.values); fl, e, n = L._dense(T["flux"], np.float32)[k], L._dense(T["flux_error"], np.float32)[k], L.nccd(T)[k]
    r, w, ok, mod, *_ = L.residual(fl, e, n, T["combined_ccds"].to_numpy()[k], Q); S, _ = L.stat(r, w); ids = T["source_id"].to_numpy()[k].tolist(); FIG2.update({i: (fl[a].copy(), e[a].copy(), mod[a].copy()) for a, i in enumerate(ids) if i in V.LINES}); o += [(x.source_id, x.bin, S[1, ids.index(x.source_id), x.bin]) for x in g.itertuples()]
o = pd.DataFrame(o, columns=["source_id", "bin", "S"]).merge(C, on=["source_id", "bin"]); print(o[["source_id", "wl", "S", "S1", "why"]].round(2).to_string(index=False)); check("strengths repeat", (o.S - o.S1).abs().max() < .05 and len(o) == len(C))

print("4. Power limits"); T = pd.concat(stars); T = T[T.use]; pl = []
for g in [T]:
    ids = g.source_id.values; ids = np.sort(rng.choice(ids, min(len(ids), 24000), replace=False))
    for k in range(0, len(ids), 4000):
        q = f"select r.source_id,r.external_apparent_grvs as grvs,s.parallax from gaiadr4.all_source_rvs r join gaiadr4.gaia_source s on s.source_id=r.source_id where s.parallax>1 and s.parallax_over_error>5 and r.source_id in ({','.join(map(str, ids[k:k+4000]))})"
        for t in range(6):
            try: a = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=300); pl.append(pd.read_csv(io.StringIO(a.text))); assert "grvs" in pl[-1]; break
            except Exception as ex: print("retry", repr(ex)[:80]); pl = pl[:-1] if len(pl) and "grvs" not in pl[-1] else pl; time.sleep(20)
W = pd.concat(pl).merge(T, on="source_id"); W["d"] = 1000 / W.parallax; W["kW"] = P.power(P.flux_limit(W.grvs, W.nccd), W.d) / 1e3; M = pd.read_csv(H + "/limits.csv"); worst = 0
for x in M.itertuples():
    k = W[(W.d >= x.d0) & (W.d < x.d1)]
    if len(k) >= 30: worst = max(worst, abs(np.log(k.kW.median() / x.kW50))); print(f"  {x.d0}-{x.d1} pc: {len(k)} stars here, median {k.kW.median():.0f} kW; whole search: {x.stars} stars, median {x.kW50:.0f} kW, below 1 MW: {x.below_1MW}, 1 in {x.below_1MW/3:.0f} (95%)")
check("median power agrees within 40%", worst < np.log(1.4))

print("5. Counts"); print("spectra", F.spectra.sum(), "files", len(F)); t = D.groupby(["cls", "sgn"]).size().unstack(fill_value=0); print(t.to_string()); w = lambda col, ln: (np.abs(D[col].values[:, None] - ln[None]) < .0755).any(1)
D["wl"] = 846 + .025 * D.bin; k = D.cls == "left"; check("no line of the last step lies at a frozen natural line", not w("wl", N.FROZEN)[k].any()); check("files all counted once", F.file.is_unique and len(F) == 6535)
check("48 lines left, 2 of them unexplained", k[D.sgn > 0].sum() == 48 == len(C) and C.why.str.startswith("UNEXPLAINED").sum() == 2)
print("6. The unexplained lines"); v = pd.DataFrame([V.steady(i) for i in V.LINES]); print(v.round(2).to_string(index=False)); check("first line is steady", v.all_visits[0] > 9 and v.weaker_random_half[0] > 6 and min(v.early[0], v.late[0]) > 5.5); o, m, e, c2, pos = V.detectors(5266564936456656128); print(o.round(1).to_string(index=False)); O = o.assign(s=o.strength / o.error); check("first line is in both telescopes and in at least three of four detector rows", (O.s[O.part == "telescope"] > 5).all() and (O.s[O.part == "row"] > 4).sum() >= 3, f"{m:.1f} +- {e:.1f}% over all visits, {100*pos:.0f}% of the visits positive, chi2 between visits {c2:.1f}"); check("second line passes only just", 3.5 < v.weaker_random_half[1] < 4.2)
w0, a, sd = V.galah(); print(f"GALAH at {w0:.2f} nm, where [O III] of a galaxy at z = 0.322 would be: {a:+.3f} +- {sd:.3f} of the light of the star"); check("no [O III] line", a + 2 * sd < .05)
print("7. Calcium emission at another velocity"); K = pd.read_csv(H + "/calcium_velocities.csv"); z = F.set_index("file"); o = []
for x in K.sample(12, random_state=int(rng.integers(1e9))).itertuples(): r = z.loc[x.file]; f, e = CV.spectrum(r.key, int(r["size"]), x.source_id); a = CV.velocity(f, e, x.gaia_velocity); o.append((x.source_id, x.gaia_velocity, x.calcium_velocity, a[1], x.strength, a[0]))
o = pd.DataFrame(o, columns=["source_id", "gaia", "calcium", "calcium_new", "strength", "strength_new"]); print(o.round(1).to_string(index=False)); check("calcium velocities repeat", (o.calcium - o.calcium_new).abs().max() < 1 and (o.strength / o.strength_new - 1).abs().max() < .02); a = K.difference.abs(); print(f"{len(K)} stars more than 50 km/s off, {(a > 200).sum()} more than 200, {(a > 600).sum()} more than 600")
if "--figure" in sys.argv: import figure; figure.draw(D, M, H + "/figure1.png"); V.draw([(i, int(C.bin[C.source_id == i].iloc[0]), *FIG2[i]) for i in V.LINES], H + "/figure2.png")
print("ALL CHECKS PASSED" if not BAD else "FAILED: " + ", ".join(BAD)); sys.exit(bool(BAD))
