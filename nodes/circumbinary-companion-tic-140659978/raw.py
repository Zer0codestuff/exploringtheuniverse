"""Raw Gaia DR4 epoch astrometry of the target from DataLink: five-parameter motion against motion plus a circular orbit, without any calibration of ours."""
import io, os, zipfile, requests, numpy as np, pandas as pd
SID = '4653000064764423040'; H = os.path.dirname(os.path.abspath(__file__))
def run(check):
    r = requests.post('https://gea.esac.esa.int/data-server/data', data=dict(ID=SID, RETRIEVAL_TYPE='EPOCH_ASTROMETRY', DATA_STRUCTURE='DATAMODEL_GAIA', FORMAT='csv', RELEASE='Gaia DR4', USE_ZIP_ALWAYS='true'), timeout=600); z = zipfile.ZipFile(io.BytesIO(r.content)); d = pd.concat([pd.read_csv(io.BytesIO(z.read(n)), low_memory=False) for n in z.namelist() if n.endswith('.csv')])
    arr = lambda s: np.array([np.nan if x.strip().lower() in ('nan', 'null', '') else float(x) for x in str(s).strip('()[] ').split(',')]); R = []
    for x in d.itertuples():
        w, e, th, t = [arr(getattr(x, c))[1:9] for c in ('centroid_pos_al', 'centroid_pos_error_al', 'scan_pos_angle', 'obs_time_tcb')]; k = np.isfinite(w + e + th + t) & (abs(w) < 1e5) & (e > 0)
        if k.sum() < 4 or not np.isfinite(float(x.obs_time_bary_corr)): continue
        m = np.median(w[k]); k &= abs(w - m) < 4 * max(1.48 * np.median(abs(w[k] - m)), np.median(e[k])); a = np.radians(th[k]); R.append((((t[k].mean() + float(x.obs_time_bary_corr)) / 1e9 / 86400 - 2739.375) / 365.25, np.arctan2(np.sin(a).mean(), np.cos(a).mean()), w[k].mean(), np.hypot(np.median(e[k]) / np.sqrt(k.sum()), .05), float(x.parallax_factor_al)))
    t, th, w, e, fp = np.array(R).T; s, c = np.sin(th), np.cos(th); X = np.column_stack([s, c, s * t, c * t, fp, s * t ** 2 * 0 + s * fp * t])[:, :5]; ok = np.ones(len(t), bool)
    for _ in range(5): q = np.linalg.lstsq(X[ok] / e[ok, None], w[ok] / e[ok], rcond=None)[0]; u = (w - X @ q) / e; ok = abs(u) < 5 * max(1, 1.48 * np.median(abs(u[ok])))
    X, w, e, t, s, c = X[ok], w[ok], e[ok], t[ok], s[ok], c[ok]; W = 1 / e[:, None]; c0 = (((w - X @ np.linalg.lstsq(X * W, w / e, rcond=None)[0]) / e) ** 2).sum(); f = np.arange(365.25 / 4000, 365.25 / 60, .02); S = []
    for g in f: A = np.column_stack([X, c * np.cos(2 * np.pi * g * t), s * np.cos(2 * np.pi * g * t), c * np.sin(2 * np.pi * g * t), s * np.sin(2 * np.pi * g * t)]); S.append((((w - A @ np.linalg.lstsq(A * W, w / e, rcond=None)[0]) / e) ** 2).sum())
    N = len(t); S = (N - 9) / 2 * np.log(c0 / np.array(S)); best = 365.25 / f[S.argmax()]
    # false-alarm rate: residuals of whole visits (gaps above 1 day) change sign together, full period scan each time
    Q0 = np.linalg.qr(X * W)[0]; B = [np.linalg.qr(np.column_stack([X, c * np.cos(2 * np.pi * g * t), s * np.cos(2 * np.pi * g * t), c * np.sin(2 * np.pi * g * t), s * np.sin(2 * np.pi * g * t)]) * W)[0] for g in f[::3]]
    r0 = w / e; r0 = r0 - Q0 @ (Q0.T @ r0); o = np.argsort(t); v = np.empty(N, int); v[o] = np.r_[0, np.cumsum(np.diff(t[o]) * 365.25 > 1)]; g = np.random.default_rng(1); r = r0[:, None] * g.choice([-1, 1], (v.max() + 1, 2000))[v]
    r2 = (r ** 2).sum(0); d0 = r2 - ((Q0.T @ r) ** 2).sum(0); A = np.array([(N - 9) / 2 * np.log(d0 / (r2 - ((b.T @ r) ** 2).sum(0))) for b in B]); M = A.max(0); near = (365.25 / f[::3] > 930) & (365.25 / f[::3] < 1100); Mn = A[near].max(0); Sn = S[::3][near].max(); beta = M.std() * 6 ** .5 / np.pi; lf = np.log10(-np.expm1(-np.exp(-(S.max() - M.mean() + .5772 * beta) / beta)))
    print('     raw epochs: %d transits used of %d, %d visits, parallax %.3f mas, 2000 flips: median %.1f, highest %.1f' % (N, len(d), v.max() + 1, q[4], np.median(M), M.max()))
    check('raw epochs, no calibration: orbit statistic', S.max(), 14, 40); check('raw epochs, no calibration: best period [d]', best, 850, 1150); print('     period limited to the TESS range 930 to 1100 d: S %.1f, reached by %d of 2000 flips' % (Sn, (Mn >= Sn).sum())); check('raw epochs, no calibration: log10 false-alarm probability, all periods', lf, -2.6, -1.3)
