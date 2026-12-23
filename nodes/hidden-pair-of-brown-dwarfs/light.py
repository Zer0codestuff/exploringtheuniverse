"""Orbit and second light of a star from the raw Gaia DR4 epochs (EPOCH_ASTROMETRY and EPOCH_IMAGE, needs the package datafusion).
data/template.npz: one-star image profile of every instrument configuration (cubic spline, 30 mas knots; TDI gate, field of view, CCD row, strip), learned from 1198 quiet stars; km = its width zero point; focus1, focus2 = common change of the image width with time in the two telescopes."""
import os, time, warnings, numpy as np, pandas as pd; from scipy.optimize import least_squares
warnings.simplefilter('ignore'); H = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data'); KN = np.arange(-540, 541, 30.); GATES = [0, 4, 7, 8, 9, 10, 11, 12]; YR = 365.25 * 86400; T0 = -2.6; Z = np.load(H + '/template.npz')
def P(v):
    if isinstance(v, str): v = v.strip('()[] ').split(',')
    elif len(v) and np.ndim(v[0]): v = np.concatenate([np.ravel(x) for x in v])
    return np.array([np.nan if x is None or str(x).strip().lower() in ('nan', 'null', 'none', '') else float(x) for x in v])
COLS = dict(astrometry='source_id transit_id obs_time_tcb obs_time_bary_corr scan_pos_angle parallax_factor_al centroid_pos_al centroid_pos_error_al transit_proc_flags ccd_proc_flags multipeak blended', image='source_id transit_id ccd_row n_samp_al n_samp_ac af19_samples sample_pos_al sample_size_al scan_pos_angle gates background'); CTX = []
def get(ids, product):
    """raw epochs of stars from the bulk files of the Gaia archive (data/files.csv names the file of every star); only the pages needed are read"""
    from datafusion import SessionContext, SessionConfig; from datafusion.object_store import Http; from concurrent.futures import ThreadPoolExecutor
    if not CTX: p = 'datafusion.execution.parquet.'; c = SessionContext(SessionConfig().set(p + 'pushdown_filters', 'true').set(p + 'enable_page_index', 'true').set('datafusion.execution.target_partitions', '1')); c.register_object_store('https://', Http('https://cdn.gea.esac.esa.int'), 'cdn.gea.esac.esa.int'); CTX.append(c)
    F = pd.read_csv(H + '/files.csv').set_index('source_id')[product]
    def one(s):
        for k in range(6):
            try: n = 't%d_%d' % (s, k); CTX[0].register_parquet(n, 'https://cdn.gea.esac.esa.int/' + F[s]); return s, CTX[0].sql('select %s from %s where source_id = %d' % (COLS[product].replace(' ', ','), n, s)).to_pandas()
            except Exception as e: err = e; time.sleep(3 * 2 ** k)
        raise err
    with ThreadPoolExecutor(3) as ex: return dict(ex.map(one, ids))
# ---------------------------------------------------------------- orbit
def transits(d):
    """one along-scan position per field transit: weighted mean of the good CCD strips AF2 to AF9"""
    R = []
    for r in d.itertuples():
        w, e, th, t, fl = (P(getattr(r, c)) for c in ('centroid_pos_al', 'centroid_pos_error_al', 'scan_pos_angle', 'obs_time_tcb', 'ccd_proc_flags')); f = np.where(np.isfinite(fl), fl, 32).astype(int); ok = np.isfinite(w + e + th + t) & (e > 0) & ((f & 1056) == 0) & np.isin(f & 15, (0, 4, 9)); ok[0] = False
        if ok.sum() < 3 or (int(r.transit_proc_flags) >> 15) & 1 or str(r.multipeak).lower() == 'true' or str(r.blended).lower() == 'true' or not np.isfinite(r.obs_time_bary_corr): continue
        m = np.median(w[ok]); ok &= abs(w - m) < 4 * np.maximum(1.4826 * np.median(abs(w[ok] - m)), np.where(e > 0, e, 1))
        if ok.sum() < 3: continue
        g = 1 / e[ok] ** 2; a = np.radians(th[ok]); R.append((((g * t[ok]).sum() / g.sum() + r.obs_time_bary_corr) * 1e-9 / YR - 7.5, np.arctan2((g * np.sin(a)).sum(), (g * np.cos(a)).sum()), (g * w[ok]).sum() / g.sum(), g.sum() ** -.5, r.parallax_factor_al, (int(r.transit_id) >> 15) & 1))
    return pd.DataFrame(R, columns=['t', 'th', 'w', 's', 'fp', 'fov']).sort_values('t').reset_index(drop=True)
def xy(t, P_, e, ph):
    M = np.mod(2 * np.pi * (t * 365.25 / P_ - ph), 2 * np.pi); E = M + e * np.sin(M)
    for _ in range(50): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E)
def fit(b, p0, jitter=0., weight=None):
    """5 astrometric parameters, telescope offset, Kepler orbit"""
    w = np.sqrt(1. if weight is None else weight) / np.hypot(b.s.values, jitter); s, c, t = np.sin(b.th.values), np.cos(b.th.values), b.t.values
    def lin(p): x, y = xy(t, np.exp(p[0]), p[1], p[2]); X = np.column_stack([s, c, t * s, t * c, b.fp, x * c, x * s, y * c, y * s, b.fov == 1]).astype(float); q = np.linalg.lstsq(X * w[:, None], b.w.values * w, rcond=None)[0]; return q, b.w.values - X @ q
    r = least_squares(lambda p: lin(p)[1] * w, [np.log(p0[0]), p0[1], p0[2]], bounds=([np.log(p0[0]) - .4, 0, p0[2] - 1], [np.log(p0[0]) + .4, .95, p0[2] + 1]), loss='soft_l1', f_scale=3., x_scale=[.01, .05, .05]); q, res = lin(r.x); A, B, F, G = q[5:9]; u, v = (A * A + B * B + F * F + G * G) / 2, A * G - B * F; a = np.sqrt(u + np.sqrt(max(u * u - v * v, 0))); return dict(P=np.exp(r.x[0]), e=r.x[1], ph=r.x[2], ti=np.array([A, B, F, G]), a=a, inc=np.degrees(np.arccos(v / a ** 2)), plx=q[4], res=res)
# ---------------------------------------------------------------- images
def spline(c, u): a = np.abs((u[..., None] - KN) / 30.); return (np.where(a < 1, 2 / 3 - a * a + a ** 3 / 2, np.where(a < 2, (2 - a) ** 3 / 6, 0)) * c[:, None, :]).sum(-1)
def der(c, u): return (spline(c, u + 2) - spline(c, u - 2)) / 4
def der2(c, u): return (spline(c, u + 6) + spline(c, u - 6) - 2 * spline(c, u)) / 36 / 2 * 1e3
def windows(d):
    """all image windows of a star after 2014-11-29, with the best one-star fit"""
    W = []
    for r in d.itertuples():
        na, nc = P(r.n_samp_al).astype(int), P(r.n_samp_ac).astype(int); y, xa, sa, g, bg, th = (P(v) for v in (r.af19_samples, r.sample_pos_al, r.sample_size_al, r.gates, r.background, r.scan_pos_angle)); n = (na * nc)[1:]
        if len(na) != 10 or n.sum() != len(y): continue
        o = np.r_[0, np.cumsum(n)]
        for k in range(1, 10):
            if na[k] not in (12, 18) or not g[k] in GATES: continue
            sky = bg[min(k, len(bg) - 1)] * (nc[k] if nc[k] > 1 else 12 * 4.42); p = np.full(18, np.nan); p[:na[k]] = y[o[k - 1]:o[k]].reshape(na[k], nc[k]).sum(1); f = (int(r.transit_id) >> 15) & 3
            if np.isfinite(p[:na[k]]).all() and np.isfinite(xa[k] + sa[k] + sky): W.append((r.transit_id, 126 * GATES.index(int(g[k])) + f * 63 + (r.ccd_row - 1) * 9 + k - 1, xa[k], sa[k], sky, nc[k], na[k], f, np.radians(th[k]), *p))
    W = np.array(W, object); tid = W[:, 0].astype('int64'); W = W[:, 1:].astype(float); K, sky = W[:, 0].astype(int), W[:, 3:4]; y = W[:, 8:] - sky; ok = np.isfinite(y); y = np.where(ok, y, 0); t = (204800e-9 * ((tid >> 17) & 0x3FFFFFFFFFF) + CLOCK) / YR - 7.5; pk = y.argmax(1)
    k = (pk > 1) & (pk < W[:, 5] - 2) & (y.max(1) > 0) & np.isfinite(Z['km'][K]) & (t > T0); d = dict(y=y, x=W[:, 1:2] + W[:, 2:3] * np.arange(18), v=np.where(ok, np.maximum(y, 0) + 1.3 * np.maximum(sky, 0) + 20 * W[:, 4:5], 1e12), K=K, fov=W[:, 6], th=W[:, 7], tid=tid, t=t); d = {a: b[k] for a, b in d.items()}; pk = pk[k]
    c = np.clip(d['y'], 0, None) * (abs(np.arange(18) - pk[:, None]) < 3); d['x0'], d['A'] = (d['x'] * c).sum(1) / c.sum(1), 1.1 * c.sum(1); return onestar(d)
CLOCK = float(np.load(H + '/template.npz')['clock']) if 'clock' in Z.files else 0.
def onestar(d, nit=10):
    c = Z['C'][d['K']].astype(float); x0, A = d['x0'].copy(), d['A'].copy()
    for it in range(nit):
        u = d['x'] - x0[:, None]; w = A[:, None] ** 2 / (d['v'] + (.003 * A[:, None]) ** 2); L = spline(c, u); X = np.stack([L, der(c, u), der2(c, u), np.full_like(L, .01)], -1); N = np.linalg.inv(np.einsum('nij,nik,ni->njk', X, X, w) + 1e-6 * np.eye(4)); p = np.einsum('nij,nj->ni', N, np.einsum('nij,ni,ni->nj', X, w, d['y'] / A[:, None]))
        if it < nit - 1: x0 = x0 - np.nan_to_num(np.clip(p[:, 1] / p[:, 0], -20, 20)); A = A * np.nan_to_num(np.clip(p[:, 0], .5, 1.5), nan=1.)
    return dict(d, x0=x0, A=A, q=1e3 * p[:, 2] / p[:, 0], eq=1e3 * np.sqrt(N[:, 2, 2]))
def track(d, o): x, y = xy(d['t'], o['P'], o['e'], o['ph']); A, B, F, G = o['rel']; return (B * x + G * y) * np.sin(d['th']) + (A * x + F * y) * np.cos(d['th'])
def share(d, off, boot=200):
    """share of the light in a second star at the along-scan offset off [mas] from the first. Free: position, flux and sky per window; constant width, sin 2th, cos 2th and telescope term per star"""
    K = d['K']; c = Z['C'][K].astype(float); u = d['x'] - d['x0'][:, None]; w = d['A'][:, None] ** 2 / (d['v'] + (.003 * d['A'][:, None]) ** 2); L = spline(c, u); T, Q = spline(c, u - off[:, None]) - L, der2(c, u); X = np.stack([L, der(c, u), np.full_like(L, .01)], -1); N = np.linalg.inv(np.einsum('nij,nik,ni->njk', X, X, w) + 1e-6 * np.eye(3)); pr = lambda z: z - np.einsum('nij,nj->ni', X, np.einsum('nij,nj->ni', N, np.einsum('nij,ni,ni->nj', X, w, z)))
    r, T, Q = pr(d['y'] / d['A'][:, None]), pr(T), pr(Q); q0 = (Z['km'][K] + np.where(d['fov'] == 0, np.interp(d['t'], Z['t'], Z['focus1']), np.interp(d['t'], Z['t'], Z['focus2']))) / 1e3; ok = np.isfinite(q0) & (abs(d['q'] - np.nanmedian(d['q'])) < 6 * np.hypot(d['eq'], 60)); r = r - q0[:, None] * Q
    B = np.stack([T, Q, Q * np.sin(2 * d['th'])[:, None], Q * np.cos(2 * d['th'])[:, None], Q * (d['fov'] == 0)[:, None]], -1); m = np.sqrt((w * r ** 2).mean(1)); w = w / np.maximum(1, m / np.nanmedian(m[ok]))[:, None] ** 2 * ok[:, None]; _, g = np.unique(d['tid'], return_inverse=True); n = g.max() + 1; NT, RT = np.zeros((n, 5, 5)), np.zeros((n, 5)); np.add.at(NT, g, np.einsum('nij,nik,ni->njk', B, B, w)); np.add.at(RT, g, np.einsum('nij,ni,ni->nj', B, r, w))
    f = lambda k: np.linalg.lstsq(NT[k].sum(0), RT[k].sum(0), rcond=None)[0][0]; rng = np.random.default_rng(1); return f(np.arange(n)), np.std([f(rng.integers(0, n, n)) for _ in range(boot)]) if boot else 0.
def inject(d, off, f): c = Z['C'][d['K']].astype(float); return onestar(dict(d, y=(1 - f) * d['y'] + f * d['A'][:, None] * spline(c, d['x'] - d['x0'][:, None] - off[:, None])))
