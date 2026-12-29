"""Round 11: the counts, by the rules frozen in LOG.md on 12-29. usage: ocopen.py PART(0|1)  counts six clusters and saves them; ocopen.py sum  joins them"""
import sys, json; sys.path[:0] = ["programs/clusters/src", "."]; import occ, ocsky as S, ocnb as B, ocinj as I, numpy as np, pandas as pd
ML = dict(zip(S.NAMES, (9.0, 8.0, 8.8, 6.8, 6.8, 8.1, 7.2, 6.9, 7.2, 7.0, 7.7, 7.0))); CLAIM = "Hyades Praesepe ComaBer NGC752 COINGaia13".split(); O = "data/clusters/r12/"
def one(s, n, k, C): c = s.count(None, opened=True, mask=k); f = s.field(k); return dict(N=[int(x) for x in c], F=[float(f[1][0]), float(f[-1][0])], C=C)
def comps(s, d, n, er, gl, ml):
    f = I.fakes(s, n, "newton", "c", d); sel = f.cut(ml, erv=99) & (f.d.G.values < gl) & (f.vel() < 11.34); i = np.clip(np.digitize(f.d.G, I.GB) - 1, 0, 5); return [float(I.comp(n, nm, er)[0][i][sel & (f.side == q)].mean()) for q, nm in ((1, "lead"), (-1, "trail"))]
if __name__ == "__main__" and sys.argv[1] != "sum":
    d = occ.catalogue(); R = {}; L = []; cen = occ.center
    for n in S.NAMES[int(sys.argv[1])::2]:
        s = occ.Cluster(d, n, tag="c"); G = s.d.G.values; m = ML[n]; C = comps(s, d, n, 8., 15.5, m); C5 = comps(s, d, n, 5., 14.5, m - 1); r = {}
        k = s.cut(m, erv=8.) & (G < 15.5); r["main"] = one(s, n, k, C); t = k & (s.vel() < 11.34); L.append(s.d[t].assign(cluster=n, y=s.X[t, 1], R=s.R[t], side=s.side[t], chi=s.vel()[t]))
        for a, b in ((10, 50), (50, 100), (100, 200), (200, 300)): r["%d-%d pc" % (a, b)] = one(s, n, s.cut(m, a, b, erv=8.) & (G < 15.5), C)
        r["bright, 5 km/s"] = one(s, n, s.cut(m - 1, erv=5.) & (G < 14.5), C5); r["no double stars"] = one(s, n, k & ~s.d.double.values, C); r["narrow in velocity"] = one(s, n, s.cut(m, erv=3.) & (G < 15.5), C)
        s = occ.Cluster(d, n, law="mond", tag="c"); r["Milgrom tube"] = one(s, n, s.cut(m, erv=8.) & (s.d.G.values < 15.5), C)
        occ.center = lambda d, n: (lambda c, v: (c, v / occ.KM, 0))(*B.cat(n)); s = occ.Cluster(d, n, tag="c"); r["centre of Hunt and Reffert"] = one(s, n, s.cut(m, erv=8.) & (s.d.G.values < 15.5), C); occ.center = cen; R[n] = r; print(n, "done", flush=True)
    json.dump(R, open(O + "open_%s.json" % sys.argv[1], "w")); pd.concat(L).to_parquet(O + "open_stars_%s.parquet" % sys.argv[1])
elif __name__ == "__main__":
    R = {**json.load(open(O + "open_0.json")), **json.load(open(O + "open_1.json"))}; arr = lambda g, v: [np.array([R[n][v][q] for n in g]) for q in "NFC"]; oth = [n for n in S.NAMES if n not in CLAIM]
    print("cluster        lead trail | field | completeness | corrected ratio, ln, error")
    for n in S.NAMES: a = R[n]["main"]; r, e, g, l = I.ratio(a["N"], a["F"], a["C"]); print("%-13s %3d %3d | %4.1f %4.1f | %.2f %.2f | %.2f  %+.2f +- %.2f" % (n, *a["N"], *a["F"], *a["C"], np.exp(r), r, e))
    for v in R["Hyades"]:
        o = []
        for nm, gp in (("ALL", S.NAMES), ("CLAIM", CLAIM), ("INDEPENDENT", oth)): r, e, g, l = I.ratio(*arr(gp, v)); dl = lambda x: np.sqrt(2 * max(0, np.interp(x, g, l) - l.min())); o.append("%s %d/%d r %.2f (ln %+.2f +- %.2f; from 1: %.1f, from 1.5: %.1f, from 2: %.1f errors)" % (nm, *arr(gp, v)[0].sum(0), np.exp(r), r, e, dl(0), dl(np.log(1.5)), dl(np.log(2))))
        print("%-28s" % v, " | ".join(o))
    r, e, g, l = I.ratio(*arr(S.NAMES, "main")); h = 2 * (l.min() - sum(I.ratio(*arr([n], "main"))[3].min() for n in S.NAMES)); print("scatter between clusters: 2 dlnL %.1f for 11" % h); print("one cluster left out:", " ".join("%s %.2f" % (n, np.exp(I.ratio(*arr([m for m in S.NAMES if m != n], "main"))[0])) for n in S.NAMES))
