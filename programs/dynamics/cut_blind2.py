"""Stage 2: own fast orbit search in the all-sky transit store for the red dwarfs of cut_blind.py, with no knowledge of DR4 orbits. Circular orbit, 160 frequencies from 1/8 to 1/0.27 per year, then the companion mass if dark. -> data/dynamics/cut/blind1.parquet"""
import sys, time, os, multiprocessing as mp, numpy as np, pandas as pd
sys.path[:0] = ['programs/dynamics', '.', 'programs/allsky']
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
FR = np.arange(.125, 3.75, .03)
def camp(A, B, F, G): u = (A * A + B * B + F * F + G * G) / 2; v = A * G - B * F; return np.sqrt(u + np.sqrt(np.maximum(u * u - v * v, 0)))
def work(nm):
    import store
    ids = IDS; src = pd.read_parquet(f'{store.OUT}/src/{nm}.parquet', columns=['source_id']); k = np.flatnonzero(np.isin(src.source_id.values, ids))
    if not len(k): return None
    d, s = store.load(nm); R = []
    for i in k:
        a, b = d['o'][i], d['o'][i + 1]
        if b - a < 40: continue
        t, th, w, sg, pf = (d[c][a:b] for c in ('t', 'th', 'w', 's', 'fw')); S, C = np.sin(th), np.cos(th); X = np.c_[S, S * t, C, C * t, pf]; W = 1 / np.hypot(sg, .08); ok = np.ones(len(t), bool)
        q0 = np.linalg.lstsq(X * W[:, None], w * W, rcond=None)[0]; mg = s.g[i] + 5 * np.log10(max(q0[4], 1e-3)) - 10
        if not (7.8 < mg < 12) or q0[4] < 1.5: continue
        for it in range(2):
            Q, _ = np.linalg.qr(X[ok] * W[ok, None]); y = w[ok] * W[ok]; y = y - Q @ (Q.T @ y); c0 = y @ y; ph = 2 * np.pi * FR[:, None] * t[ok]; Z = np.stack([C[ok] * np.cos(ph), S[ok] * np.cos(ph), C[ok] * np.sin(ph), S[ok] * np.sin(ph)], -1) * W[ok][None, :, None]; Z = Z - np.einsum('ij,fjk->fik', Q, np.einsum('ij,fik->fjk', Q, Z)); M = np.einsum('fij,fik->fjk', Z, Z) + 1e-9 * np.eye(4); v = np.einsum('fij,i->fj', Z, y); x = np.linalg.solve(M, v[..., None])[..., 0]; dc = (x * v).sum(1); j = dc.argmax()
            if it == 0:
                r = y - Z[j] @ x[j]; g = np.abs(r) < 5 * max(1.4826 * np.median(np.abs(r)), .5); q = np.flatnonzero(ok); ok = np.zeros(len(t), bool); ok[q[g]] = True
        p = np.linalg.lstsq(np.c_[X, C * np.cos(2 * np.pi * FR[j] * t), S * np.cos(2 * np.pi * FR[j] * t), C * np.sin(2 * np.pi * FR[j] * t), S * np.sin(2 * np.pi * FR[j] * t)][ok] * W[ok, None], w[ok] * W[ok], rcond=None)[0]; n = ok.sum(); red = (c0 - dc[j]) / (n - 10); A_, B_, F_, G_ = p[5:9]; ca = np.linalg.inv(M[j]) * max(red, 1); a_ = camp(*p[5:9]); gr = np.array([(camp(*(p[5:9] + 1e-4 * e)) - a_) / 1e-4 for e in np.eye(4)]); R.append((s.source_id[i], s.g[i], n, 1 / FR[j], a_, np.sqrt(gr @ ca @ gr), p[4], c0 / n, red, dc[j]))
    return pd.DataFrame(R, columns='source_id g n P a ea plx red0 red dchi2'.split())
def init(i): global IDS; IDS = i
if __name__ == '__main__':
    import store; d = pd.read_parquet('data/dynamics/cut/blind0.parquet'); ids = np.unique(d.source_id.values); L = store.names(); t0 = time.time(); R = []; print(len(ids), 'stars', len(L), 'files', flush=True)
    with mp.get_context('spawn').Pool(3, initializer=init, initargs=(ids,), maxtasksperchild=200) as p:
        for i, r in enumerate(p.imap_unordered(work, L, chunksize=8)):
            if r is not None: R.append(r)
            if i % 1000 == 999: print(i + 1, sum(map(len, R)), round(time.time() - t0), 's', flush=True)
    r = pd.concat(R, ignore_index=True); r.to_parquet('data/dynamics/cut/blind1.parquet'); print('DONE', len(r))
