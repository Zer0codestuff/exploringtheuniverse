"""Group check of the candidates called single, without a model of the impostor (LOG.md 05:40, point 2).   usage: candgroup.py select | show
select: quiet stars with the same G, colour, parallax and metallicity for every candidate, no known orbit or acceleration -> out/candctl.csv (one per single or pair host, for the raw windows), data/planets/cand/match.parquet
show: mean second light, brightness excess in G and Ks, image width of hosts against controls, per bin of planet mass"""
import sys; sys.path[:0] = ['.', 'programs/planets/src']; import numpy as np, pandas as pd; from gdr4 import tap; from scipy.spatial import cKDTree; D, O = 'data/planets/cand/', 'programs/planets/out/'
def ks(ids):
    R = [tap.tap(f"select n.source_id, t.ks_m, t.j_m, t.ph_qual, n.angular_distance from gaiadr3.tmass_psc_xsc_best_neighbour as n join gaiadr3.tmass_psc_xsc_join as x on x.clean_tmass_psc_xsc_oid=n.clean_tmass_psc_xsc_oid join gaiadr1.tmass_original_valid as t on t.designation=x.original_psc_source_id where n.source_id in ({','.join(map(str, ids[i:i + 800]))})") for i in range(0, len(ids), 800)]; return pd.concat(R).drop_duplicates('source_id').set_index('source_id')
if sys.argv[1] == 'select':
    w = pd.read_parquet(O + 'candeval.parquet'); h = pd.read_parquet(D + 'hostphot.parquet').drop_duplicates('source_id').set_index('source_id'); h = h[h.index.isin(w.index)]; p = pd.read_parquet(D + 'pool.parquet').drop_duplicates('source_id').set_index('source_id'); p = p[~p.index.isin(pd.read_csv(O + 'win_cand.csv').source_id) & (p.parallax / p.parallax_error > 30)]
    ft = lambda x: np.column_stack([x.phot_g_mean_mag / .25, x.bp_rp / .025, np.log(x.parallax) / .08, x.mh_xgboost / .08]); ok = np.isfinite(ft(p)).all(1); p = p[ok]; h = h[np.isfinite(ft(h)).all(1)]; t = cKDTree(ft(p)); d, k = t.query(ft(h), k=24); used, M = set(), []
    c = p.index[np.unique(k[d < 2.5])]; N = pd.concat([tap.tap(f"select source_id from gaiadr4.{T} where source_id in ({','.join(map(str, c[i:i + 1500]))})") for T in ('nss_two_body_orbit', 'nss_acceleration_astro', 'nss_non_linear_spectro') for i in range(0, len(c), 1500)]); bad = set(N.source_id); print('pool', len(p), 'neighbours', len(c), 'with a DR4 orbit or trend', len(bad), flush=True)
    for i in np.random.default_rng(0).permutation(len(h)):
        n = 0
        for dd, q in zip(d[i], k[i]):
            s = p.index[q]
            if dd < 2.5 and s not in used and s not in bad: used.add(s); M.append((h.index[i], s, n, dd)); n += 1
            if n == 3: break
    M = pd.DataFrame(M, columns='host source_id rank dist'.split()); print('hosts with controls', M.host.nunique(), 'controls', len(M)); K = ks(list(h.index) + M.source_id.tolist()); K.to_parquet(D + 'ks.parquet'); M.to_parquet(D + 'match.parquet')
    L = pd.read_csv(O + 'win_cand.csv').drop_duplicates('source_id').set_index('source_id'); m = M[(M['rank'] == 0) & M.host.map(w.verdict).isin(['single', 'pair'])]; x = L.reindex(m.host).reset_index(drop=True); x.insert(0, 'source_id', m.source_id.values); x['host'] = m.host.values; x['role'] = 'target'; x.to_csv(O + 'candctl.csv', index=False); print('control windows wanted', len(x))
if sys.argv[1] == 'list':                                          # control windows for every decidable host, chosen by the expected signal and not by the result (a choice by verdict would bias the mean light low)
    w = pd.read_parquet(O + 'candeval.parquet'); M = pd.read_parquet(D + 'match.parquet'); L = pd.read_csv(O + 'win_cand.csv').drop_duplicates('source_id').set_index('source_id'); m = M[(M['rank'] == 0) & M.host.map(w.xT / w.s).ge(3)]; x = L.reindex(m.host).reset_index(drop=True); x.insert(0, 'source_id', m.source_id.values); x['host'] = m.host.values; x['role'] = 'target'; x.to_csv(O + 'candctl.csv', index=False); print('decidable hosts', (w.xT / w.s).ge(3).sum(), 'control windows wanted', len(x), 'G<16', (L.phot_g_mean_mag.reindex(m.host) < 15.95).sum())
if sys.argv[1] == 'show':
    w = pd.read_parquet(O + 'candeval.parquet'); M = pd.read_parquet(D + 'match.parquet'); K = pd.read_parquet(D + 'ks.parquet'); H = pd.concat([pd.read_parquet(D + 'hostphot.parquet'), pd.read_parquet(D + 'pool.parquet')]).drop_duplicates('source_id').set_index('source_id')
    good = K.ph_qual.astype(str).str[2].eq('A') & (K.angular_distance < .5); H['ks'] = K.ks_m.where(good).reindex(H.index); dm = 5 * np.log10(H.parallax / 100); H['MG'], H['MK'] = H.phot_g_mean_mag + dm, H.ks + dm
    F = ['bp_rp', 'mh_xgboost']; bins = [.3, .8, 1.1, 1.5, 2., 2.6, 3.4, 5]; ctl = M.source_id.unique(); C = H.loc[ctl]; cof = {}
    A_, B_ = M[M['rank'] == 0].set_index('host').source_id, M[M['rank'] == 1].set_index('host').source_id; j = A_.index.intersection(B_.index); X = H.loc[A_[j], F].values - H.loc[B_[j], F].values; c = H.loc[A_[j], 'bp_rp'].values; b = np.digitize(c, bins)
    for m in ('MG', 'MK'):                                         # slope of the main sequence between two controls of one host, per colour bin, takes out the small remaining mismatch in colour and metallicity
        y = H.loc[A_[j], m].values - H.loc[B_[j], m].values
        for q in range(len(bins) + 1): k = (b == q) & np.isfinite(y) & (abs(y) < .6); cof[m, q] = np.linalg.lstsq(X[k], y[k], rcond=None)[0] if k.sum() > 40 else np.zeros(2)
    def excess(i, s, m): d = H.loc[i, F].values - H.loc[s, F].values; q = np.digitize(H.loc[i, 'bp_rp'].values, bins); return -(H.loc[i, m].values - H.loc[s, m].values - np.array([d[a] @ cof[m, q[a]] for a in range(len(q))]))      # positive = brighter
    for m in ('MG', 'MK'): M['e' + m] = excess(M.host.values, M.source_id.values, m)
    E = M.groupby('host')[['eMG', 'eMK']].mean(); w = w.join(E); N = pd.DataFrame({m: excess(A_[j].values, B_[j].values, m) for m in ('MG', 'MK')}, index=j); w['nMG'], w['nMK'] = N.MG, N.MK
    import os; from candeval import table
    if os.path.exists(O + 'candctl_fit.csv'):
        cf = pd.read_csv(O + 'candctl_fit.csv'); cl = pd.read_csv(O + 'candctl.csv').set_index('source_id'); cf = cf[cf.ff.notna()].drop_duplicates('source_id').set_index('source_id'); cf['host'] = cl.host; cf = cf.set_index('host'); w['cx'] = cf.ff - cf.med; w['cs'] = np.hypot(1.3 * cf.eff, cf.sc); w['cw'] = cf.const - cf.consts
    w['wd'] = w.const - w.consts; w['mp'] = w.m2_lower * 1047.57; w['dec'] = w.xT / w.s >= 3; rng = np.random.default_rng(1)
    def mean(v, clip=None):                                        # mean of the middle: values beyond 5 robust sigma left out, error by bootstrap
        v = np.asarray(v, float); v = v[np.isfinite(v)]
        if len(v) < 8: return np.nan, np.nan, len(v), np.nan
        md = np.median(v); s = 1.4826 * np.median(abs(v - md)); k = abs(v - md) < 5 * s; b = [rng.choice(v[k], k.sum()).mean() for _ in range(400)]; return v[k].mean(), np.std(b), int(k.sum()), 1 - k.mean()
    def wmean(x, s, T): k = np.isfinite(x + s + T); r = x[k] / T[k]; g = 1 / ((s[k] / T[k]) ** 2 + .15 ** 2); m = (r * g).sum() / g.sum(); b = [np.average(r[i], weights=g[i]) for i in (rng.integers(0, len(r), len(r)) for _ in range(400))]; return m, np.std(b), int(k.sum())      # second light in units of the expected light of a pair with this wobble; floor .15 so that no star dominates
    def line(lab, u):
        o = f'{lab:26s} n {len(u):5d} |'
        for m, n in (('eMG', 'G'), ('nMG', 'null'), ('eMK', 'K'), ('nMK', 'null')): a = mean(u[m]); o += ' %s %+.4f+-%.4f (out %.1f%%)' % (n, a[0], a[1], 100 * a[3])
        d = u[u.dec]
        if len(d) > 7 and 'cx' in d: a = wmean(d.x.values, d.s.values, d.xT.values); c = wmean(d.cx.values, d.cs.values, d.xT.values); o += ' | light (1 = all pairs) n %d %+.3f+-%.3f, control %+.3f+-%.3f' % (len(d), a[0], a[1], c[0], c[1]); q = mean(d.wd - d.cw); o += ' | width^2 %+.1f+-%.1f' % q[:2]
        print(o, flush=True)
    L_ = w.pexo > .5; line('likely', w[L_]); line('likely, single', w[L_ & (w.verdict == 'single')]); line('all single', w[w.verdict == 'single']); line('pairs', w[w.verdict == 'pair']); line('p 0.05-0.2', w[w.pexo.between(.05, .2)]); line('p<0.05', w[w.pexo < .05]); line('known', w[w.known_system.notna()])
    for a, b in ((0, 2), (2, 4), (4, 6), (6, 9), (9, 13), (13, 25), (25, 80)): line(f'likely {a}-{b} MJ', w[L_ & w.mp.between(a, b)]); line(f'single {a}-{b} MJ', w[(w.verdict == 'single') & w.mp.between(a, b)])
    w.drop(columns=[c for c in w if w[c].dtype == object and c not in ('verdict', 'known_system', 'comments')]).to_parquet(O + 'candgroup.parquet')
if sys.argv[1] == 'bright':                                       # brightness at equal colour, metallicity and distance, G free: hosts against random quiet stars, main sequence redder than bp_rp 1.0
    w = pd.read_parquet(O + 'candeval.parquet'); h = pd.read_parquet(D + 'hostphot.parquet').drop_duplicates('source_id').set_index('source_id'); h['plx'] = w.parallax.reindex(h.index); p = pd.read_parquet(D + 'pool2.parquet').drop_duplicates('source_id').set_index('source_id'); p['plx'] = p.parallax; p = p[~p.index.isin(h.index) & (p.parallax_error / p.parallax < .02)]
    for d in (h, p): d['MG'] = d.phot_g_mean_mag + 5 * np.log10(d.plx / 100)
    cut = lambda d: d[d.bp_rp.between(1., 3.2) & (d.MG > 4.8 + 1.0 * (d.bp_rp - 1)) & (d.phot_g_mean_mag < 15) & np.isfinite(d.mh_xgboost + d.MG)]; hs, ps = cut(h), p[p.bp_rp.between(.95, 3.3) & (p.MG > 4.8 + 1.0 * (p.bp_rp - 1)) & np.isfinite(p.mh_xgboost + p.MG)]
    ft = lambda x: np.column_stack([x.bp_rp / .05, x.mh_xgboost / .08, np.log(x.plx.clip(upper=8)) / .3]); t = cKDTree(ft(ps)); rng = np.random.default_rng(2)
    def ex(d, skip=0):                                             # brighter than the main sequence of its neighbours: local fit in colour, metallicity, ln parallax, median residual taken out
        dd, k = t.query(ft(d), k=150 + skip); dd, k = dd[:, skip:], k[:, skip:]; o = np.full(len(d), np.nan); fd, fp, mg = ft(d), ft(ps), ps.MG.values; lim = 16 + 5 * np.log10(ps.plx.values / 100); mh = d.MG.values
        for i in range(len(d)):
            j = k[i][(dd[i] < 2.5) & (lim[k[i]] > mh[i] + 1)]      # neighbours at distances where a star one magnitude fainter would still be in the pool
            if len(j) < 25: continue
            X = np.column_stack([np.ones(len(j)), fp[j] - fd[i]]); y = mg[j]; g = np.ones(len(j), bool)
            for _ in range(6):
                b = np.linalg.lstsq(X[g], y[g], rcond=None)[0]; r = y - X @ b; s = 1.4826 * np.median(abs(r[g])); g = (r > -2 * max(s, .03)) & (r < 3 * max(s, .03))      # lean to the single star side
            o[i] = b[0] - d.MG.values[i]
        return o
    hs['e'] = ex(hs); q = ps.sample(6000, random_state=3); q = q[q.phot_g_mean_mag < 15]; q['e'] = ex(q, 1); z = np.nanmedian(q.e); w['eMG'] = hs.e - z; q['e'] -= z; q = q[np.isfinite(q.e)]; ok = w.eMG.notna(); w['mp'] = w.m2_lower * 1047.57; tq = cKDTree(ft(q)); ix = w.index[ok]; kq = tq.query(ft(h.loc[ix]), k=5)[1]; w.loc[ix, [f'quiet{j}' for j in range(5)]] = q.e.values[kq]; w[['eMG'] + [f'quiet{j}' for j in range(5)]].to_parquet(O + 'candbright.parquet')
    def line(lab, k):
        u = w[k & ok]; e = u.eMG
        if len(u) < 10: return
        c = q.iloc[tq.query(ft(h.loc[u.index]), k=5)[1].ravel()].e; B = lambda v: (np.std([np.median(rng.choice(v, len(v))) for _ in range(300)]), np.std([np.clip(rng.choice(v, len(v)), -.4, .9).mean() for _ in range(300)])); m = lambda v: np.clip(v, -.4, .9).mean(); print('%-22s n %4d | mean excess %+.3f +- %.3f (quiet %+.3f) median %+.3f +- %.3f (quiet %+.3f) | above 0.4 mag %.1f%% (quiet %.1f%%)' % (lab, len(u), m(e), B(e.values)[1], m(c), e.median(), B(e.values)[0], c.median(), 100 * (e > .4).mean(), 100 * (c > .4).mean()), flush=True)
    L_ = w.pexo > .5; S = w.verdict == 'single'; line('pairs', w.verdict == 'pair'); line('p<0.05', w.pexo < .05); line('p 0.05-0.2', w.pexo.between(.05, .2)); line('p 0.2-0.5', w.pexo.between(.2, .5)); line('likely', L_); line('all single', S); line('likely and single', L_ & S); line('single, p<0.5', S & ~L_)
    for a, b in ((0, 3), (3, 6), (6, 9), (9, 13), (13, 25), (25, 80)): line(f'single {a}-{b} MJ', S & w.mp.between(a, b))
