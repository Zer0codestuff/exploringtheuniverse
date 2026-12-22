"""Frozen analysis of the wide-binary gravity test (see PREREG.md). Stages:
  control   only pairs with g_N > 1e-9 m/s^2 (bins 3 and 4), never reads the sealed file
  dry SEED CASE   replaces every velocity by a synthetic universe (pipeline test)
  unseal    checks the hashes in PREREG.sha256, opens wb_sealed.parquet and runs everything"""
import os, sys, json, hashlib, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import wbfit as F, wbtrip as Tr, wb_mock2 as M
from wbtrip import D
H = os.path.dirname(os.path.abspath(__file__)); FROZEN = ["PREREG.md", "wb_run.py", "wbfit.py", "wbmodel.py", "wbtrip.py", "wb_mock2.py", "epveto.py", "epinj.py"]; DATA = ["wb_sealed.parquet", "wb_cat.parquet", "epstats.parquet", "wbtt_inj.npz", "epinj.parquet"]
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()


def sample():
    c = M.quality(pd.read_parquet(D + "wb_cat.parquet")); s = pd.read_parquet(D + "epstats.parquet"); s = s[s.n >= 20].set_index("source_id")
    for l in ("C2", "C3"):
        ok = Tr.ok(s, l); c[l] = c.source_id1.map(ok).fillna(False).astype(bool) & c.source_id2.map(ok).fillna(False).astype(bool)
    c["ep"] = c.source_id1.isin(s.index) & c.source_id2.isin(s.index); return c


def run(c, TB, TT, S, xmax=5.0):
    c = c[np.isfinite(c.x) & (c.x < xmax)]; return M.fit(c.x.values, c.psi.values, c.sig.values, c.lg.values, TB, TT, S, xmax=xmax)


def line(tag, R, n=None):
    a = R[0]; print("%-22s n=%5d | gamma %s | A=%.2f [%.2f,%.2f] lnL(A1/A0)=%.1f K=%.2f | tied A=%.2f [%.2f,%.2f] lnL %.1f f=%.2f" % (tag, sum(r["n"] for r in R), " ".join("%.2f(%.2f)" % (r["gamma"], (r["hi"] - r["lo"]) / 2) for r in R), a["A"], a["Alo"], a["Ahi"], a["Adl"], a["AK"], a["tA"], a["tAlo"], a["tAhi"], a["tAdl"], a["focc"]), flush=True)
    return dict(tag=tag, bins=[{k: float(r[k]) for k in ("n", "gamma", "lo", "hi", "alpha", "f3", "tg", "tlo", "thi")} for r in R], **{k: float(a[k]) for k in ("A", "Alo", "Ahi", "Adl", "AK", "tA", "tAlo", "tAhi", "tAdl", "tAK", "focc")})


def everything(c, out):
    TB = F.binaries(); z = np.load(D + "wbtt_inj.npz"); T = {l: (z["T"][i], z["S"][i]) for i, l in enumerate(Tr.LEV)}; O = []; g = lambda tag, k, lev="C2", **kw: O.append(line(tag, run(c[k], TB, *T[lev], **kw))); C2 = c.C2
    g("PRIMARY C2", C2); g("C1 no epoch veto", c.ep, "C1"); g("C1 all pairs", c.ep | True, "C1"); g("C3 strict veto", c.C3, "C3"); g("rejected by C2", c.ep & ~C2, "C1")
    for x in (2.0, 3.0): g("C2 x<%g" % x, C2, xmax=x)
    for l in ("short", "wide", "twin", "lowq"):
        d = Tr.inj(); li = Tr.LEV.index("C2"); T["C2" + l] = (Tr.build(l, nproc=4, n=150000, levs=("C2",))[0], Tr.survival(d, l)[li]); g("C2 law " + l, C2, "C2" + l)
    m = (c.M1 + c.M2); md = np.median(m[C2]); g("C2 low mass", C2 & (m < md)); g("C2 high mass", C2 & (m >= md)); g("C2 d<150pc", C2 & (c.plx > 1000 / 150)); g("C2 d>150pc", C2 & (c.plx <= 1000 / 150)); g("C2 RUWE<1.15", C2 & (c.ruwe1 < 1.15) & (c.ruwe2 < 1.15)); g("C2 |dms|<0.4", C2 & (c.dms1.abs() < .4) & (c.dms2.abs() < .4)); g("C2 sig<0.07", C2 & (c.sig < .07))
    e = np.sqrt(c.radial_velocity_error1 ** 2 + c.radial_velocity_error2 ** 2 + .3 ** 2); g("C2 RV consistent", C2 & ((c.radial_velocity1 - c.radial_velocity2).abs() < 3 * e + 2 * c.vc)); g("C2 |b|>30", C2 & (c.gb1.abs() > 30))
    for tag, sh in (("beta low bins +0.15", (.15, .15, .15, 0, 0)), ("beta low bins -0.15", (-.15, -.15, -.15, 0, 0)), ("beta = 0", -F.BETA)):
        be = F.BETA + np.array(sh); li = Tr.LEV.index("C2"); T["b"] = (Tr.build("std", nproc=4, n=150000, levs=("C2",), beta=be)[0], z["S"][li]); O.append(line("C2 " + tag, run(c[C2], F.binaries(be, nproc=4), *T["b"])))
    json.dump(O, open(out, "w"), indent=1); return O


if __name__ == "__main__":
    st = sys.argv[1]; c = sample()
    if st == "control":
        TB = F.binaries(); z = np.load(D + "wbtt_inj.npz")
        for l, k in (("C1", c.ep), ("C2", c.C2), ("C3", c.C3)):
            i = Tr.LEV.index(l)
            for b in (3, 4):
                q = c[k & (c.lg >= F.GB[b]) & (c.lg < F.GB[b + 1])]; r, L = F.fit_bin(q.x.values, q.psi.values, q.sig.values, TB[b], z["T"][i][b], M.FC[b], full=True); a, g, f = np.unravel_index(L.argmax(), L.shape); sc = np.clip(np.digitize(q.sig, F.SC) - 1, 0, 3); H0 = np.histogram(q.x, F.XB)[0]
                E = sum(((1 - M.FC[b]) * ((1 - F.F3[f]) * TB[b][a, g, s] / TB[b][a, g, s].sum() + F.F3[f] * z["T"][i][b][g, s] / z["T"][i][b][g, s].sum()) + M.FC[b] * F.CH).sum(1) * (sc == s).sum() for s in range(4)); k5 = E > 5
                print(l, "bin", b, "n", len(q), "gamma %.3f [%.3f, %.3f] alpha %.2f f3 %.2f | median psi %.1f | chi2 x-histogram %.1f / %d" % (r["gamma"], r["lo"], r["hi"], r["alpha"], r["f3"], q.psi.median(), ((H0 - E)[k5] ** 2 / E[k5]).sum(), k5.sum() - 4))
    elif st == "dry":
        I = M.table(); rng = np.random.default_rng(int(sys.argv[2])); s = c.copy(); g, law, foc, ecc, fly = M.SUITE[sys.argv[3]]; import wb_mock as M1
        c = M.synth(c, I, M.SUITE[sys.argv[3]], rng); everything(c, D + "wb_dry.json")
    elif st == "unseal":
        for l in open(H + "/PREREG.sha256"):
            h, p = l.split(); assert sha(p) == h, p + " changed after the freeze"
        z = pd.read_parquet(D + "wb_sealed.parquet").set_index("pid"); c["x"] = c.pid.map(z.x); c["psi"] = c.pid.map(z.psi); c.to_parquet(D + "wb_open.parquet"); everything(c, D + "wb_result.json")
