"""Goal G: light and eccentricity together. Each class (dark, dwarf, pair, wd + dwarf) has its light likelihood; dark and the rest have their own eccentricity histogram, learned by EM from the data (two separation ranges). Corrects the leak of dwarf pairs into the dark class.
Check: a made-up mix with known labels, eccentricities drawn from the learned histograms. -> par/share_J.parquet (p = p dark). python parjoint.py [A|B]"""
import sys, os; V = sys.argv[1] if len(sys.argv) > 1 else "A"; sys.argv = ["x", V]; import numpy as np, pandas as pd
D = "data/dynamics/par/"; EB = np.array([0, .03, .06, .1, .15, .2, .3, .45, .6, 1.01]); EP = [.05, .15, .3, .5, .8, 1.3, 2.1, 3.4, 5.5, 9]
def em(L, reach, grp, zone, e, it=400, fe=None):
    """grp: period bin (own shares), zone: separation range (own eccentricity histograms)"""
    L = L.copy(); [L.__setitem__((reach[:, j] < .01, j + 1), -300) for j in range(3)]; q = np.exp(L - L.max(1, keepdims=True)); G, Z = grp.max() + 1, zone.max() + 1; f = np.full((G, 4), .25); k = np.digitize(e, EB) - 1; nb = len(EB) - 1; H = np.ones((Z, 2, nb)) / nb if fe is None else fe
    for _ in range(it):
        w = np.stack([H[zone, 0, k]] + [H[zone, 1, k]] * 3, 1); r = q * f[grp] * w; r /= r.sum(1, keepdims=True); f = np.array([r[grp == i].mean(0) if (grp == i).any() else f[i] for i in range(G)])
        if fe is None: H = np.array([[np.bincount(k[zone == z], weights=x[zone == z], minlength=nb) + .5 for x in (r[:, 0], 1 - r[:, 0])] for z in range(Z)]); H /= H.sum(-1, keepdims=True)
    return r[:, 0], f, H
if __name__ == "__main__":
    u = pd.read_parquet(D + f"share_{V}.parquet"); u = u[u.m2.between(.45, 1.1) & u.Py.between(.05, 9)].reset_index(drop=True); L = u[["L0", "Ls", "Lp", "Lw"]].values; re = u[["rs", "rp", "rw"]].values; gr = np.digitize(u.Py, EP) - 1; zo = (u.a > 1.2).astype(int).values + (u.a > 2.8).values; e = u.eccentricity.values
    p, f, H = em(L, re, gr, zo, e); u["p_light"] = u.p; u["p"] = p; print("light alone %.0f, light and eccentricity %.0f" % (u.p_light.sum(), p.sum())); print("e histogram, dark:", H[:, 0].round(2).tolist(), "\n   rest:", H[:, 1].round(2).tolist()); T = pd.DataFrame(dict(P=gr, a=p, b=u.p_light)).groupby("P").sum().round(0); print(T.T.to_string())
    import parshare as S; S.g = np.random.default_rng(9); g = np.random.default_rng(10); R = []
    for lo, hi in ((.05, .8), (.8, 2.1), (2.1, 9)):      # made-up mixes with the measured shares of each range
        k = u.Py.between(lo, hi).values; h = u[k].reset_index(drop=True); fr = np.array([p[k].mean(), *(f[gr[k], 1:].mean(0))]); fr = np.r_[fr[0], fr[1], fr[2] + fr[3]]; fr /= fr.sum(); lab = g.choice(3, len(h), p=fr); mm = h.copy(); mm["m2"] = np.where(lab == 0, g.normal(.6, .06, len(h)).clip(.47, .9), h.m2); X = [S.fake(mm[lab == i].reset_index(drop=True), n) for i, n in enumerate(("dark", "dwarf", "pair"))]; U = np.concatenate([S.fam(x) for x in X]); lb = np.repeat([0, 1, 2], [len(x) for x in X]); z = np.concatenate([zo[k][lab == i] for i in range(3)]); eb = np.array([g.choice(len(EB) - 1, p=H[a, int(b > 0)]) for a, b in zip(z, lb)]); ee = (EB[eb] + EB[eb + 1]) / 2
        a1, f1, _ = em(U[:, :4], U[:, 4:], np.zeros(len(U), int), z, ee); _, _, b1 = S.F.share(U, n=0); R.append(((lb == 0).sum(), a1.sum(), b1.sum())); print("mix P %.2f to %.2f: %d stars, true dark %d, light and eccentricity %.0f, light alone %.0f; p > 0.5: finds %.2f of the dark, %.3f of the others" % (lo, hi, len(U), *R[-1], (a1[lb == 0] > .5).mean(), (a1[lb > 0] > .5).mean()), flush=True)
    u.to_parquet(D + ("share_J.parquet" if V == "A" else "share_JB.parquet"))
