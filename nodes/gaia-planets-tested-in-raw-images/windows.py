"""Second light in Gaia's raw image windows. Two similar stars on the orbit that the astrometry shows stretch the image along the line that joins them; a dark companion does not.
data/tracks.csv: relative orbit of an equal pair (period [d], e, phase at J2017.5, Thiele-Innes A B F G in mas, Kepler's third law). data/transits.csv.gz: excess along-scan variance q [mas^2] of every transit (up to 9 CCDs, weight w [1e-6 mas^-4]) of
42 candidates and 1198 reference stars, against the line-spread functions in data/template.npz (cubic spline, 30 mas knots; one per TDI gate, field of view, CCD row and strip).
Model per star: q = f(1-f) D^2 + constant + sin 2th + cos 2th + telescope, D = separation along the scan. f = share of the light in the second star."""
import io, os, zipfile, warnings, numpy as np, pandas as pd
warnings.simplefilter('ignore', RuntimeWarning); H = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data'); KN = np.arange(-540, 541, 30.); GATES = [0, 4, 7, 8, 9, 10, 11, 12]
def separation(o, t):
    M = np.mod(2 * np.pi * (t * 365.25 / o.period - o.phase), 2 * np.pi); E = M + o.e * np.sin(M)
    for _ in range(60): E = E - (E - o.e * np.sin(E) - M) / (1 - o.e * np.cos(E))
    x, y = np.cos(E) - o.e, np.sqrt(1 - o.e ** 2) * np.sin(E); return o.B * x + o.G * y, o.A * x + o.F * y
def slope(v, o):
    E, N = separation(o, v.t.values); D2 = (E * np.sin(v.th.values) + N * np.cos(v.th.values)) ** 2; X = np.column_stack([D2, np.ones(len(v)), np.sin(2 * v.th), np.cos(2 * v.th), v.fov == 1]).astype(float); y = v.q.values; w = np.sqrt(v.w.values); k = np.ones(len(y), bool)
    for _ in range(4): b = np.linalg.lstsq(X[k] * w[k, None], y[k] * w[k], rcond=None)[0]; r = y - X @ b; k = abs(r) < 5 * max(1.4826 * np.median(abs(r[k])), 10)
    A = X[k] * w[k, None]; return b[0], np.sqrt(np.linalg.pinv(A.T @ A)[0, 0] * ((r[k] * w[k]) ** 2).sum() / max(k.sum() - 5, 1))
def measure():
    """second light and its error of the 42 candidates: slope on the star's own track minus the median of 60 reference stars of the same flux on the same track"""
    T = pd.read_csv(f'{H}/tracks.csv').set_index('source_id'); V = pd.read_csv(f'{H}/transits.csv.gz'); G = {s: g.sort_values('t') for s, g in V[V.role == 'target'].groupby('source_id')}; R = {s: g.sort_values('t') for s, g in V[V.role == 'ref'].groupby('source_id') if len(g) > 20}; F = pd.Series({s: g.flux.iloc[0] for s, g in R.items()}); out = {}
    for s, o in T.iterrows():
        f, e = slope(G[s], o); near = np.log(F / G[s].flux.iloc[0]).abs().sort_values(kind='stable').index[:60]; z = np.array([slope(R[r], o)[0] for r in near]); out[int(s)] = (f - np.median(z), np.hypot(1.3 * e, (np.quantile(z, .84) - np.quantile(z, .16)) / 2))
    return pd.DataFrame(out, index=['x', 's']).T
def spline(c, u): a = np.abs((u[..., None] - KN) / 30.); return (np.where(a < 1, 2 / 3 - a * a + a ** 3 / 2, np.where(a < 2, (2 - a) ** 3 / 6, 0)) * c[:, None, :]).sum(-1)
def raw(s):
    """download the image windows of one star (Gaia DataLink, EPOCH_IMAGE), measure q per transit again and fit the second light"""
    import requests; P = lambda v: np.array([np.nan if x.strip().lower() in ('nan', 'null', '') else float(x) for x in str(v).strip('()[] ').split(',')]); z = np.load(f'{H}/template.npz'); C, off = z['C'].astype(float), z['km'].astype(float); W = []
    b = requests.post('https://gea.esac.esa.int/data-server/data', data=dict(ID=str(s), RETRIEVAL_TYPE='EPOCH_IMAGE', DATA_STRUCTURE='DATAMODEL_GAIA', FORMAT='csv', RELEASE='Gaia DR4', USE_ZIP_ALWAYS='true'), timeout=600).content; z = zipfile.ZipFile(io.BytesIO(b)); d = pd.read_csv(io.BytesIO(z.read(z.namelist()[0])))
    for r in d.itertuples():
        na, nc = P(r.n_samp_al).astype(int), P(r.n_samp_ac).astype(int); y, xa, sa, g, bg = (P(v) for v in (r.af19_samples, r.sample_pos_al, r.sample_size_al, r.gates, r.background)); n = (na * nc)[1:]
        if len(na) != 10 or n.sum() != len(y): continue
        o = np.r_[0, np.cumsum(n)]
        for k in range(1, 10):
            if na[k] not in (12, 18) or not g[k] in GATES: continue
            sky = bg[min(k, len(bg) - 1)] * (nc[k] if nc[k] > 1 else 12 * 4.42); p = np.full(18, np.nan); p[:na[k]] = y[o[k - 1]:o[k]].reshape(na[k], nc[k]).sum(1)
            if np.isfinite(p[:na[k]]).all() and np.isfinite(xa[k] + sa[k] + sky): W.append((r.transit_id, 126 * GATES.index(int(g[k])) + ((int(r.transit_id) >> 15) & 3) * 63 + (r.ccd_row - 1) * 9 + k - 1, xa[k], sa[k], sky, nc[k], na[k], *p))
    W = np.array(W, object); tid = W[:, 0].astype('int64'); W = W[:, 1:].astype(float); K, sky = W[:, 0].astype(int), W[:, 3:4]; y = W[:, 6:] - sky; ok = np.isfinite(y); y = np.where(ok, y, 0); x = W[:, 1:2] + W[:, 2:3] * np.arange(18); v = np.where(ok, np.maximum(y, 0) + 1.3 * np.maximum(sky, 0) + 20 * W[:, 4:5], 1e12); pk = y.argmax(1); k = (pk > 1) & (pk < W[:, 5] - 2) & (y.max(1) > 0) & np.isfinite(off[K]); y, x, v, K, tid, pk = y[k], x[k], v[k], K[k], tid[k], pk[k]
    c = np.clip(y, 0, None) * (abs(np.arange(18) - pk[:, None]) < 3); x0, A = (x * c).sum(1) / c.sum(1), 1.1 * c.sum(1); c = C[K]
    for it in range(10):
        u = x - x0[:, None]; w = A[:, None] ** 2 / (v + (.003 * A[:, None]) ** 2); L0 = spline(c, u); X = np.stack([L0, (spline(c, u + 2) - spline(c, u - 2)) / 4, (spline(c, u + 6) + spline(c, u - 6) - 2 * L0) / 72 * 1e3, np.full_like(L0, .01)], -1); N = np.linalg.inv(np.einsum('nij,nik,ni->njk', X, X, w) + 1e-6 * np.eye(4)); p = np.einsum('nij,nj->ni', N, np.einsum('nij,ni,ni->nj', X, w, y / A[:, None]))
        if it < 9: x0 = x0 - np.nan_to_num(np.clip(p[:, 1] / p[:, 0], -20, 20)); A = A * np.nan_to_num(np.clip(p[:, 0], .5, 1.5), nan=1.)
    q = pd.DataFrame(dict(transit_id=tid, q=1e3 * p[:, 2] / p[:, 0] - off[K], e=1e3 * np.sqrt(N[:, 2, 2]))); q = q[np.isfinite(q.q + q.e)]; q = q[abs(q.q - q.groupby('transit_id').q.transform('median')) < 5 * np.hypot(q.e, 40)]; q['w'] = 1 / (q.e ** 2 + 1600.); q['qw'] = q.q * q.w; q = q.groupby('transit_id')[['qw', 'w']].sum()
    t = pd.read_csv(f'{H}/transits.csv.gz'); t = t[t.source_id == s].set_index('transit_id'); j = t.join((q.qw / q.w).rename('new'), how='inner'); o = pd.read_csv(f'{H}/tracks.csv').set_index('source_id').loc[s]; f1, f0 = slope(j.assign(q=j.new).sort_values('t'), o), slope(j.sort_values('t'), o)
    print('   %d: %d of %d transits downloaded, image width against the table: correlation %.3f; slope on the track %.3f, from the table %.3f +- %.3f' % (s, len(j), len(t), np.corrcoef(j.new, j.q)[0, 1], f1[0], f0[0], f0[1])); return len(j) > .8 * len(t) and abs(f1[0] - f0[0]) < max(f0[1], .01)
