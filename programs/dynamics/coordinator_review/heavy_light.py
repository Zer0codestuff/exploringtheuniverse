"""Are the 'dark' companions of 0.95 to 1.2 solar masses dark as a group? Mean Ks excess against ordinary white dwarf companions of matched host stars, and what a white dwarf + red dwarf pair would add."""
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
o = pd.read_csv('nodes/heavy-white-dwarfs-eccentric-orbits/orbits.csv.gz').dropna(subset=['K_excess', 'bp_rp'])
o['MG'] = o.G + 5 * np.log10(o.parallax) - 10
o = o[o.K_excess.abs() < .3]; ref = o[o.dark & o.M2_if_dark.between(.55, .70)]
rng = np.random.default_rng(1)


def matched(x, k=8):
    """Ks excess of each star minus the median of the k nearest hosts of ordinary white dwarfs in colour and absolute magnitude."""
    r = []
    for s in x.itertuples():
        q = ref[ref.source_id != s.source_id]; d = np.hypot((q.bp_rp - s.bp_rp) / .05, (q.MG - s.MG) / .3); n = q.loc[d.nsmallest(k).index]
        r.append((s.K_excess - n.K_excess.median(), d.nsmallest(k).max()))
    r = np.array(r); return r[:, 0], r[:, 1]


print('host matched Ks excess [mag] and mean eccentricity')
R = {}
for lab, dark in (('dark', True), ('not dark', False)):
    for a, b in ((.55, .70), (.70, .80), (.80, .95), (.95, 1.2), (1.2, 1.6)):
        x = o[(o.dark == dark) & o.M2_if_dark.between(a, b)]; d, far = matched(x); g = far < 3; R[lab, a] = (x[g], d[g])
        bs = [np.mean(rng.choice(d[g], g.sum())) for _ in range(2000)]
        print(f"{lab:9s} {a:.2f} to {b:.2f}: {g.sum():4d} of {len(x):4d}  mean {d[g].mean():+.4f} +- {np.std(bs):.4f}  median {np.median(d[g]):+.4f}  scatter {1.48*np.median(abs(d[g]-np.median(d[g]))):.3f}  e {x.e[g].mean():.3f}")
x, d = R['dark', .95]; l, dl = R['dark', .55]
print('heavy, chance that both groups have the same excess: p = %.1e' % mannwhitneyu(d, dl).pvalue)
# Ks light of a red dwarf beside a host: Mann et al. 2019, coarse table of absolute Ks against mass
mk = lambda m: np.interp(m, [.1, .15, .2, .3, .4, .5, .6, .7], [9.9, 8.6, 8.0, 7.2, 6.5, 5.95, 5.25, 4.7])
for m in (.2, .3, .4, .5, .6): print(f"   white dwarf + red dwarf of {m:.1f} Msun beside a host with M_K = 3.2 adds {2.5*np.log10(1+10**(-.4*(mk(m)-3.2))):.3f} mag; two such red dwarfs {2.5*np.log10(1+2*10**(-.4*(mk(m)-3.2))):.3f}")
s = 1.48 * np.median(abs(dl - np.median(dl)))
for cut in (0, .02, .03):
    t = x[d < cut]; u = x[d >= cut]
    print(f"heavy ones with excess below {cut:.2f}: {len(t)} stars, mean e {t.e.mean():.3f} +- {t.e.std()/max(len(t),1)**.5:.3f}, against ordinary p = {mannwhitneyu(t.e, l.e, alternative='greater').pvalue:.1e}; above: {len(u)} stars, mean e {u.e.mean():.3f} +- {u.e.std()/len(u)**.5:.3f}")
# share of really dark ones: mixture of the ordinary (dark) and the 'not dark' excess distributions, both measured
from scipy.stats import gaussian_kde
nd = R['not dark', .95][1]; p, q = gaussian_kde(dl)(d), gaussian_kde(nd)(d); f = np.linspace(0, 1, 501); L = np.array([np.log(k * p + (1 - k) * q).sum() for k in f]); c = np.exp(L - L.max()); c /= c.sum(); cu = c.cumsum()
print('share of really dark ones among the %d heavy: best %.2f, 95%% %.2f to %.2f' % (len(d), f[L.argmax()], f[np.searchsorted(cu, .025)], f[np.searchsorted(cu, .975)]))
t = x.assign(excess=d.round(3)).sort_values('excess'); print(t[['source_id', 'volume', 'G', 'bp_rp', 'M1', 'P', 'e', 'M2_if_dark', 'K_excess', 'excess', 'fluxratio_dr4', 'p_dark']].to_string(index=False))
print('\nabove 1.2 solar masses, star by star'); x, d = R['dark', 1.2]; print(x.assign(excess=d.round(3))[['source_id', 'G', 'bp_rp', 'M1', 'P', 'e', 'M2_if_dark', 'K_excess', 'excess', 'fluxratio_dr4', 'p_dark']].sort_values('M2_if_dark').to_string(index=False))
