"""Audit, point 4: residual images of strongly VARIABLE stars, own width measurement -> out/dust6.txt, data/planets/dusty/varshape.parquet"""
import sys; sys.path[:0] = ['.', 'nodes/k-dwarf-hidden-by-its-own-dust/lib']; sys.dont_write_bytecode = True; import numpy as np, pandas as pd, image as IM; from gdr4 import tap; S = 4404112795931977984
def main():
    out = open('programs/planets/out/dust6.txt', 'w')
    def say(*a): print(*a, flush=True); print(*a, file=out, flush=True)
    c = pd.read_csv('nodes/k-dwarf-hidden-by-its-own-dust/image_controls.csv'); F = c.groupby('file').source_id.agg(['min', 'max', 'size']); F['reg'] = F['min'].values >> 55; print(F.to_string()); o = []
    for f, r in F.iterrows():
        lo, hi = int(r['min']) >> 55 << 55, ((int(r['min']) >> 55) + 1 << 55) - 1
        g = tap.tap(f'select source_id, ra, dec, phot_g_mean_mag, bp_rp, ruwe, phot_g_mean_flux as f, phot_g_mean_flux_error as ef, phot_g_n_obs as n, ipd_frac_multi_peak as mp from gaiadr4.gaia_source where source_id between {lo} and {hi} and phot_g_mean_mag between 12.5 and 13.05 and bp_rp between 0.9 and 2.1 and phot_g_mean_flux_error * sqrt(phot_g_n_obs) > 0.02 * phot_g_mean_flux'); g['file'] = f; o.append(g)
    v = pd.concat(o).drop_duplicates('source_id'); v['var'] = np.sqrt(v.n) * v.ef / v.f; v = v[(v.mp <= 2) & (v.ruwe < 1.25) & ~v.source_id.isin(c.source_id)].reset_index(drop=True); say(len(v), 'variable stars; var > 0.04:', (v['var'] > .04).sum())
    I = IM.images(pd.concat([c[['source_id', 'file']], v[['source_id', 'file']]])); c = c[c.source_id.isin(I)].reset_index(drop=True); v = v[v.source_id.isin(I)].reset_index(drop=True); say('images:', len(c), 'controls,', len(v), 'variable'); np.save('data/planets/dusty/me.npy', I[S])
    yy, xx = np.mgrid[:102, :102]; X, Y = (xx - 50.5) * 30., (yy - 50.5) * 30.; r = np.hypot(X, Y); J = np.array([I[k] for k in c.source_id], float) / (10 ** (-.4 * (c.phot_g_mean_mag.values - 12.978)))[:, None, None]
    def temp(sg): g = np.exp(-r ** 2 / 2 / sg ** 2) / (2 * np.pi * sg ** 2) * 900; m = r < 330; return m, np.stack([(g * (X * X / sg ** 2 - 1) / 2 / sg ** 2)[m], (g * (Y * Y / sg ** 2 - 1) / 2 / sg ** 2)[m], (g * X * Y / sg ** 4)[m], g[m], np.ones(m.sum())], 1)      # change of an image of width sg for 1 mas^2 more variance in x, y, covariance; flux; background
    def width(D, sg=62.): m, A = temp(sg); k = np.isfinite(D[m]); q = np.linalg.lstsq(A[k], D[m][k] / 114343.6, rcond=None)[0]; h = np.hypot((q[0] - q[1]) / 2, q[2]); return (q[0] + q[1]) / 2 + h, (q[0] + q[1]) / 2 - h, np.degrees(np.arctan2(2 * q[2], q[1] - q[0])) / 2 % 180, q[3]
    def rel(im, ra, de, g, col, me=None):
        w = np.hypot((c.ra - ra) * np.cos(np.radians(de)), c.dec - de) / 3 + abs(c.bp_rp - col) / .25 + abs(c.phot_g_mean_mag - g) / .05; w = w.values.copy()
        if me is not None: w[me] = 99
        return im - np.nanmedian(J[np.argsort(w)[:40]], 0)
    for sg in (62., 80.):
        a = np.array([width(rel(J[i], *c.loc[i, ['ra', 'dec', 'phot_g_mean_mag', 'bp_rp']], me=i), sg) for i in range(len(c))]); b = np.array([width(rel(I[q.source_id] / 10 ** (-.4 * (q.phot_g_mean_mag - 12.978)), q.ra, q.dec, q.phot_g_mean_mag, q.bp_rp), sg) for q in v.itertuples()]); i = np.where(c.source_id == S)[0][0]
        say('width used %.0f mas: star %.1f by %.1f, position angle %.0f, flux term %.4f; controls median %.2f, 99%% %.2f, wider %d' % (sg, *a[i], np.median(np.delete(a[:, 0], i)), np.quantile(np.delete(a[:, 0], i), .99), (np.delete(a[:, 0], i) >= a[i, 0]).sum()))
        for lo, hi in ((.02, .03), (.03, .04), (.04, .06), (.06, .1), (.1, 9)): k = v['var'].between(lo, hi); say('   variability %.2f to %.2f: %d stars, long axis median %.2f, 90%% %.2f, max %.2f; as wide as the star: %d' % (lo, hi, k.sum(), *(np.quantile(b[k, 0], (.5, .9, 1)) if k.any() else (np.nan,) * 3), (b[k, 0] >= a[i, 0]).sum()))
        if sg == 62.: v['maj'], v['mino'], v['pa'] = b[:, 0], b[:, 1], b[:, 2]; v.to_parquet('data/planets/dusty/varshape.parquet'); q = v[v['var'].between(.03, .07)].sort_values('maj').tail(12); say(q[['source_id', 'phot_g_mean_mag', 'bp_rp', 'ruwe', 'var', 'maj', 'mino', 'pa']].round(3).to_string())
    print('DONE')
if __name__ == '__main__': main()
