"""Goal I, velocities of all heavy companions of red dwarfs together: common scale R (1 = dark companion as the positions predict, sign free per star), null = orbits exchanged between stars. usage: rdrv.py <fits.parquet> <out.csv>"""
import sys; sys.path[:0] = ['.', 'programs/planets/src']; import numpy as np, pandas as pd, os; from hvrv import curve, rv, prof; from types import SimpleNamespace as NS
F = pd.read_parquet(sys.argv[1]); F = F.set_index('source_id') if 'source_id' in F else F; F = F.drop(columns=[c for c in ('phot_g_mean_mag', 'M1', 'M2', 'wdhost', 'grp', 'period') if c in F]); S = pd.read_parquet('data/planets/hv/rdsel.parquet'); F = F[F.P.notna()].join(S[['phot_g_mean_mag', 'M1', 'M2', 'wdhost', 'grp', 'period']]); F = F[~F.wdhost.astype(bool) & (F.M2 > .85) & (F.P > 100)]; Rs = np.arange(-3, 3.01, .2); rng = np.random.default_rng(3); D = {}
for s in F.index:
    if os.path.exists(f'data/cache/epoch/EPOCH_PARAMETERS_RVS_SINGLE/{s}.parquet'):
        t, v, e = rv(s)
        if len(v) >= 10: D[s] = (t, v, e)
orb = lambda s: NS(TA=F.TA[s], TB=F.TB[s], TF=F.TF[s], TG=F.TG[s], inclination=F.inc[s], semi_major_axis=F.a[s], parallax=F.plx[s], ph=F.ph[s], period=F.P[s], eccentricity=F.e[s])
def like(s, q):                                                    # ln L(|R|) relative to R = 0, sign averaged
    t, v, e = D[s]; c, K = curve(orb(q), t); n = -prof(v, e, c - np.median(c), Rs)[:, 0]; z = len(Rs) // 2; p, m = n[z:] - n[z], n[z::-1] - n[z]; return np.logaddexp(p, m) - np.log(2), K, np.ptp(c)
R = Rs[len(Rs) // 2:]; T = 0; O = []; ids = list(D)
for s in ids: l, K, pp = like(s, s); T = T + l; O.append(dict(source_id=s, G=F.phot_g_mean_mag[s], M2=F.M2[s], e=F.e[s], n=len(D[s][1]), err=np.median(D[s][2]), K=K, range=pp, best=R[l.argmax()], lnL1=l[np.argmin(abs(R - 1))], lnLbest=l.max()))
o = pd.DataFrame(O); o.to_csv(sys.argv[2], index=False); print(o.sort_values('lnLbest', ascending=False).round(2).to_string()); k = T > T.max() - .5; k2 = T > T.max() - 2; print('stars', len(ids), 'common R', R[T.argmax()].round(2), '68%%: %.1f to %.1f, 95%%: %.1f to %.1f' % (R[k].min(), R[k].max(), R[k2].min(), R[k2].max()), 'ln L over R = 0: %.1f, at R = 1: %.1f' % (T.max(), T[np.argmin(abs(R - 1))]), flush=True); N = []
for i in range(12):
    q = rng.permutation(ids);
    while (q == np.array(ids)).any(): q = rng.permutation(ids)
    N.append(sum(like(s, x)[0] for s, x in zip(ids, q))[np.argmin(abs(R - 1))])
print('orbits exchanged: ln L at R = 1:', np.round(N, 1)); print('RDRV DONE')
