"""Final occurrence of giants (P 100 to 1400 d) around M dwarfs within 25 pc. Uniform cuts, applied alike to stars, detections and injections: S > 22, S_acc > 15, and (option) per-transit CCD scatter below the 95% point of single stars of the same G and colour, which removes every one of 40 known 44 to 120 mas pairs."""
import sys, json; sys.path.insert(0, 'programs/planets/src'); from occ import *; from scipy.stats import gamma, binom, poisson
SC, SA, PL, PH, ML, MH = 22., 15., 100, 1400, .3, 13.; b = pd.read_parquet(O + 'b25k.parquet').drop_duplicates('sid'); al, us = host(b); I = pd.read_parquet(O + 'occ_inj2.parquet'); R = pd.read_parquet(O + 'hamp2.parquet')
s = us.merge(R[['med']], left_on='sid', right_index=True, how='left'); q = s[(s.lfap > -2) & (s.rms1 < 2.2 * s.se) & s.med.notna()]; X, Y, Z = q.G.values, q.C.values, np.log(q.med.values)
def ref(g, c): o = np.argsort(((X - g) / .6) ** 2 + ((Y - c) / .25) ** 2)[:80]; m = np.median(Z[o]); return m, 1.4826 * np.median(abs(Z[o] - m))
e = np.array([ref(g, c) for g, c in zip(s.G, s.C)]); s['ratio'] = np.exp(np.log(s.med) - e[:, 0]); s['rz'] = (np.log(s.med) - e[:, 0]) / e[:, 1]; cut = s[s.sid.isin(q.sid)].ratio.quantile(.95); s['clean'] = s.ratio < cut; s[['sid', 'ratio', 'rz', 'clean']].to_parquet(O + 'ratio.parquet'); print('scatter ratio cut', round(cut, 3), 'usable', len(s), 'clean', s.clean.sum())
acc = 'S_acc' if 'S_acc' in s else 'Sacc'; d = s[(s.S > SC) & s.P.between(PL, PH) & s.m.between(ML * MJE, MH * MJE)].copy(); d['ok'] = (d[acc] > SA)
print(d.sort_values('M')[['gj', 'M', 'plx', 'G', 'P', 'e', 'm', 'S', acc, 'ratio', 'rz', 'clean', 'ok']].round(2).to_string(index=False)); I = I.merge(s[['sid', 'clean']], on='sid', how='left'); print('injections', len(I))
meas = (I.S > SC) & (I.Sacc > SA) & I.Pf.between(PL, PH) & I.mf.between(ML, MH); box = I.P.between(PL, PH) & I.m.between(ML, MH); w = I.m ** -.3; out = []
for cl in (False, True):
    for lab, m0, mh in (('0.3 to 13', .3, 13.), ('0.3 to 3', .3, 3.), ('1 to 13', 1., 13.)):
        for lo, hi in ((.075, .66), (.075, .2), (.2, .35), (.35, .66), (.2, .66)):
            i = I.M.between(lo, hi) & (I.clean.eq(True) if cl else True); T = s[s.M.between(lo, hi) & (s.clean if cl else True)]; me = meas & I.mf.between(m0, mh); bo = box & I.m.between(m0, mh); C = (w * (me & i)).sum() / (w * (bo & i)).sum(); D = d[d.ok & d.sid.isin(T.sid) & d.m.between(m0 * MJE, mh * MJE)]; k = len(D); f = gamma.ppf([.025, .16, .5, .84, .975], k + .5) / (len(T) * C)
            out.append(dict(clean=cl, mass=lab, lo=lo, hi=hi, n=len(T), k=k, comp=C, neff=len(T) * C, f=f[2], f16=f[1], f84=f[3], f025=f[0], f975=f[4], ninj=int((bo & i).sum()))); print('%-5s %-9s M* %.3f-%.2f: stars %4d found %2d completeness %.2f -> %.2f%% [%.2f, %.2f] (95%%: %.2f to %.2f)' % ('clean' if cl else 'all', lab, lo, hi, len(T), k, C, *(100 * f[[2, 1, 3, 0, 4]])))
o = pd.DataFrame(out); o.to_csv(O + 'occ4.csv', index=False)
for cl in (False, True):
    for lab in ('0.3 to 3', '0.3 to 13'):
        a, c = [o[(o.clean == cl) & (o.mass == lab) & (o.lo == x) & (o.hi == y)].iloc[0] for x, y in ((.075, .2), (.2, .66))]; r = np.random.default_rng(1); u = r.gamma(a.k + .5, 1 / a.neff, 200000) / r.gamma(c.k + .5, 1 / c.neff, 200000); pr = a.neff / (a.neff + c.neff); p1 = binom.sf(a.k - 1, a.k + c.k, pr); print('ratio late/early', 'clean' if cl else 'all', lab, 'k', a.k, c.k, np.percentile(u, [2.5, 16, 50, 84, 97.5]).round(2), 'P(late at least this high | equal rates) %.4f' % p1, 'P(late rate < early) %.4f' % (u < 1).mean())
