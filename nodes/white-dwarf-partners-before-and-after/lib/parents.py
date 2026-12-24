"""Light test, eccentricity, leak calibration and the recipes for the second mass transfer. All steps of the node in one place."""
import os, sys; H = os.path.dirname(os.path.abspath(__file__)) + "/"; sys.path.insert(0, H); import numpy as np, pandas as pd, lightfam as F, parratio; from dwdrecipe import rgb, agb, rl, RS; from scipy.special import logsumexp
X_ = np.geomspace(.01, 30, 3000); LO0 = F.LO.copy()
def m2dark(A, M1): """companion mass if it is dark"""; return np.array([np.interp(a, X_ / (X_ + m)**(2 / 3), X_) for a, m in zip(A, M1)])
def prep(d): d = d.copy(); d["azero_gspphot"] = 0.; d["mh_gspphot"] = d.mh_gspphot.fillna(-.1); d["plx"] = d.parallax; d["MG"] = d.phot_g_mean_mag + 5 * np.log10(d.plx) - 10; d["b"] = 0.; return d
def usable(d): m, e = F.clean(d); return np.isfinite(m[:, :3]).all(1) & np.isfinite(m[:, 5]) & (np.isfinite(m[:, 3:]).sum(1) >= 2)
def train(q, heavy=False):
    """zero point from quiet stars; returns it and the quarter of the stars kept for the made-up companions"""
    F.LO = np.array([-.1, .8, -1.2, 0]) if heavy else LO0; q = prep(q); q = q[usable(q) & q.ipd_frac_multi_peak.fillna(0).lt(3)].sample(frac=1, random_state=4).reset_index(drop=True); n = int((.7 if heavy else .75) * len(q)); return F.Zero(q[:n]), q[n:].reset_index(drop=True)
def family(d, Z): return F.family(d, Z, d.A.values, d.sA.values, d.plx.values, d.M1.values)
EB = np.array([0, .03, .06, .1, .15, .2, .3, .45, .6, 1.01]); EP = [.05, .15, .3, .5, .8, 1.3, 2.1, 3.4, 5.5, 9]
def em(L, reach, grp, zone, e, it=400, fe=None):
    """shares of dark, dwarf, pair, white dwarf + dwarf per group, with one eccentricity histogram for the dark and one for the rest, learned from the data"""
    L = L.copy(); [L.__setitem__((reach[:, j] < .01, j + 1), -300) for j in range(3)]; q = np.exp(L - L.max(1, keepdims=True)); G, Z = grp.max() + 1, zone.max() + 1; f = np.full((G, 4), .25); k = np.digitize(e, EB) - 1; nb = len(EB) - 1; h = np.ones((Z, 2, nb)) / nb if fe is None else fe
    for _ in range(it):
        w = np.stack([h[zone, 0, k]] + [h[zone, 1, k]] * 3, 1); r = q * f[grp] * w; r /= r.sum(1, keepdims=True); f = np.array([r[grp == i].mean(0) if (grp == i).any() else f[i] for i in range(G)])
        if fe is None: h = np.array([[np.bincount(k[zone == z], weights=x[zone == z], minlength=nb) + .5 for x in (r[:, 0], 1 - r[:, 0])] for z in range(Z)]); h /= h.sum(-1, keepdims=True)
    return r[:, 0], f, h
def mock(kind, n, q, g, heavy=False):
    """companions drawn first, selected afterwards like the data"""
    out = []; m = 0; top = 1.8 if heavy else 1.3
    while m < n:
        t = q.iloc[g.integers(0, len(q), 4 * n)].reset_index(drop=True); t = t if heavy else t[t.MG.between(3.6, 6.2)].reset_index(drop=True); M1 = F.mlr.mass(t.MG.values); k = len(t)
        if kind == "dark": A = F.Apull(M1, g.normal(.6, .07, k).clip(.45, 1.1), 0.)
        else:
            if kind == "dwarf": rr = [g.uniform(.2, 1, k) * .97 * M1]
            else: tot = g.uniform(.3, top, k); x = g.uniform(.3, 1, k); rr = [np.clip(tot / (1 + x), .1, .97 * M1), np.clip(tot * x / (1 + x), .1, None)]
            l = sum(10**(-.4 * (F.absmag(r)[:, 0] - t.MG.values)) for r in rr); A = F.Apull(M1, sum(rr), l); t = F.add_light(t, rr if len(rr) > 1 else rr[0], t.plx.values)
        t["MG"] = t.phot_g_mean_mag + 5 * np.log10(t.plx) - 10; t["M1"] = F.mlr.mass(t.MG.values); t["A"] = A * (1 + .04 * g.standard_normal(k)); t["sA"] = .05 * t.A; t = t[t.A > .05]; t["m2"] = m2dark(t.A.values, t.M1.values); t = t[t.m2.between(.45, 1.1) & (t.MG.between(1.2, 3.2) if heavy else t.M1.between(.8, 1.3))]; out.append(t); m += len(t)
    return pd.concat(out)[:n].reset_index(drop=True)
def analyse(c, Z, q, heavy=False, cal=None, seed=21, N=1500):
    """c: companions. Returns the table with p (light alone), p (with eccentricity), weight w (leak and unusable stars corrected), and the calibration"""
    c = prep(c); c["sA"] = c.A * np.hypot(.04, np.minimum(c.ea / c.a0, .5)); ok = usable(c); c = c[ok].reset_index(drop=True); c["a"] = np.cbrt((c.M1 + c.m2) * c.Py**2); U = family(c, Z); gr = np.digitize(c.a, [.35, .85, 1.7, 2.8]) if heavy else np.clip(np.digitize(c.Py, EP) - 1, 0, 8); zo = (c.a > 1.2).astype(int).values + (0 if heavy else (c.a > 2.8).values); c["pl"] = 0.
    for b in np.unique(gr): k = gr == b; c.loc[k, "pl"] = F.share(U[k], n=0)[2]
    c["p"], f, h = em(U[:, :4], U[:, 4:], gr, zo, c.eccentricity.values); er = np.zeros(gr.max() + 1)
    if cal is None:
        g = np.random.default_rng(seed); M = {k: family(mock(k, N, q, g, heavy), Z) for k in ("dark", "dwarf", "pair")}; cal = np.ones(gr.max() + 1); pure = {k: F.share(M[k], n=0)[0][0] for k in M}
        def count(tr, z, s, n): r = np.random.default_rng(s); lb = r.choice(3, n, p=tr / tr.sum()); V = np.array([M[("dark", "dwarf", "pair")[i]][r.integers(N)] for i in lb]); e = np.array([r.choice(len(EB) - 1, p=h[z, int(i > 0)]) for i in lb]); _, ff, _ = em(V[:, :4], V[:, 4:], np.zeros(n, int), np.zeros(n, int), (EB[e] + EB[e + 1]) / 2, it=150, fe=h[z:z + 1]); d = ff[0]; return np.r_[d[0], d[1], d[2] + d[3]]
        for b in range(len(cal)):
            k = gr == b; z = int(np.bincount(zo[k]).argmax()); obs = np.r_[f[b, 0], f[b, 1], f[b, 2] + f[b, 3]]; tr = obs.copy()
            for it in range(8): tr = np.maximum(tr + .8 * (obs - count(tr, z, it, 5000)), 1e-3); tr /= tr.sum()
            cal[b] = tr[0] / obs[0]; er[b] = np.std([count(tr, z, 50 + j, k.sum())[0] for j in range(12)]) / max(obs[0], 1e-3)
    else: pure = None
    c["w"] = c.p * cal[gr] / ok.mean(); return c, cal, er, pure
# recipes
E = np.array([.1, .2, .35, .6, .85, 1.7, 2.8, 4., 7.]); MC = np.r_[np.linspace(.15, .47, 65), np.linspace(.525, 1.0, 96)]; ifmr = lambda m: np.where(m < 2.85, .489 + .08 * m, .184 + .187 * m); SC = np.linspace(-1, 1, 201); SB = .15
def contact(a, Mg, Mo): R = np.where(MC < .48, rgb(np.minimum(MC, .47)), agb(MC, Mg[:, None])) * RS; R = np.where((MC > .48) & (MC > ifmr(Mg)[:, None]), 0, R); R = np.where((Mg[:, None] > 2.1) & (MC < .33), 0, R); f = R >= (a * rl(Mg / Mo))[:, None]; return np.where(f.any(1), MC[f.argmax(1)], np.nan)
def dying(kind): m1, m2, w, _, _ = parratio.run(out=True, N=1_500_000, seed=5, **{"base": {}, "Smax2": dict(Smax=2.), "young": dict(tc=.6, slope=2., fexp=1.)}[kind]); return m2, w / w.sum()
def setup(u, my, shift, rad, wind, n=6000):
    g = np.random.default_rng(11); w = u.w.values / u.w.sum(); k = g.choice(len(u), n, p=w); a = u.a.values[k] * np.exp(.08 * g.standard_normal(n)) * shift; Mg0 = my[0][g.choice(len(my[0]), n, p=my[1])]; Mo = np.clip(u.m2.values[k], .45, 1.1); mc = contact(a / rad, Mg0, Mo); on = mc > .48; m6, m3 = np.nan_to_num(mc, nan=.6), np.nan_to_num(mc, nan=.3)
    Mg = np.where(on, Mg0 - wind * (Mg0 - m6), Mg0); a2 = a * np.where(on, (Mg0 + Mo) / (Mg + Mo), 1); return dict(a0=a, a=a2, Mg0=Mg0, Mg=Mg, Mo=Mo, mc=mc, R=np.where(mc < .48, rgb(np.minimum(m3, .47)), agb(m6, Mg)) * RS, no=np.isnan(mc))
def final(s, rec, p):
    Mg, Mo, mc, R, ai = s["Mg"], s["Mo"], s["mc"], s["R"], s["a"]; M = Mg + Mo; q0, q = Mg / Mo, mc / Mo
    if rec == "alpha": af = mc * Mo / 2 / (Mg * (Mg - mc) / (p * R) + Mg * Mo / 2 / ai)
    elif rec == "gamma": h = 1 - p * (Mg - mc) / M; af = np.nan_to_num(ai * np.where(h > 0, h, np.nan)**2 * (Mg * Mo)**2 / M * (mc + Mo) / (mc * Mo)**2, nan=1e-4)
    else: af = p * ai * (q0 / q)**2 * (1 + q0) / (1 + q) * np.exp(2 * (q - q0))
    return np.where(s["no"], s["a0"] * (s["Mg0"] + Mo) / (ifmr(s["Mg0"]) + Mo), af)
def deviance(n, lam, sel, sb, RC, RSD=.12):
    """profiled over R (log-normal prior) and, with sb > 0, over a free error per bin"""
    l = np.maximum(lam[..., None, sel] * (RC * 10**SC)[:, None], .05); m = n[..., sel][..., None, :]; d = np.zeros(np.broadcast_shapes(l.shape, m.shape))
    if sb:
        for _ in range(6): y = l * np.exp(d); d = d - (y - m + d / sb**2) / (y + 1 / sb**2)
    y = l * np.exp(d); v = (2 * (y - m + np.where(m > 0, m * np.log(np.maximum(m, 1e-9) / y), 0)) + ((d / sb)**2 if sb else 0)).sum(-1) + (SC / RSD)**2; k = v.argmin(-1); return v.min(-1), k
RECIPES = {"one alpha lambda": ("alpha", np.geomspace(.1, 20, 24)), "one gamma": ("gamma", np.linspace(1., 2.4, 29)), "stable for all": ("stable", np.array([1., .85, .7, .55, .4, .3, .2]))}
