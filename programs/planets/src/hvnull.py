"""Check of the faint light seen beside three heavy companions: other bright stars (planet hosts called single and ordinary white dwarf hosts, G within 0.7 mag) on the same track; light by halves of the time and by telescope; free place of the second star. usage: CLIST=win_hv hvnull.py fit"""
src = open('programs/planets/src/hvshare.py').read(); src = src[src.index("src = open("):src.index("; src = src[:src.index(\"R.to_csv")]; import os, sys; g_ = globals(); exec(src); src = src[:src.rindex("if __name__")]; exec(compile(src, 'x', 'exec')); from multiprocessing import Pool
S3 = [6706374111666408960, 2920505850647963392, 6000433903695851520, 2182400190235793536, 1522039450816350336, 5219699838168437504, 5814431415723089792]
if __name__ == '__main__':
    z = np.load('programs/planets/out/hv_cm.npz') if os.path.exists('programs/planets/out/hv_cm.npz') else None; t = np.load('nodes/hidden-pair-of-brown-dwarfs/data/template.npz'); bl.CM = (t['t'], {1: t['focus1'], 2: t['focus2']}); E = pd.read_parquet(O + 'candfinal.parquet'); E = E[(E.verdict == 'single') & E.phot_g_mean_mag.between(8, 11.4)]; wd = cw.L[cw.L.role2 == 'white dwarf']; G = pd.concat([E.phot_g_mean_mag, wd.phot_g_mean_mag]); G = G[~G.index.duplicated()]; print(len(G), 'bright comparison stars', flush=True); C_ = {}
    for s in S3:
        d = prep(s); r = cw.L.loc[s]; o = orbit(r); P_ = lambda e, k=1.: -k * proj(o, e['t'], e['th']); n = (G - r.phot_g_mean_mag).abs().sort_values(); n = n[(n < .9) & (n.index != s)].index[:70]; v = []
        for i in n:
            try: C_.setdefault(i, prep(int(i)))
            except Exception: C_[i] = None
            if C_[i] is not None and len(C_[i]['t']) > 150: v.append(share(C_[i], P_(C_[i])))
        v = np.array(v); f = share(d, P_(d), 200); sub = lambda k: {a: b[k] for a, b in d.items()}; tm = np.median(d['t']); h = [share(sub(k), P_(sub(k)), 60)[:2] for k in (d['t'] < tm, d['t'] >= tm, d['fov'] == 1, d['fov'] == 2)]; sc = [(k, share(d, P_(d, k))) for k in (.5, .75, 1., 1.25, 1.5)]
        print(s, 'G %.2f' % r.phot_g_mean_mag, 'f %.4f +- %.4f' % f[:2], '| %d others: median %.4f, 16-84%% %.4f %.4f, max %.4f, above %d' % (len(v), np.median(v), *np.quantile(v, [.16, .84]), v.max(), (v >= f[0]).sum()), '| halves, telescopes', ' '.join('%.3f+-%.3f' % q for q in h), '| separation scale', ' '.join('%.2f:%.4f' % q for q in sc), flush=True)
