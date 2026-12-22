"""Independent posterior for astrometry-only orbits: P, e, phase drawn from the prior (log-uniform, uniform, uniform), the four Thiele-Innes constants integrated analytically and reweighted
to the isotropic, log-uniform-mass prior (Jacobian 1/(a^4 sin^2 i)). No chains, no autocorrelation. Boxes shrink in 4 rounds; effective sample size reported. tis.py sid [sid ...] -> out/tis.jsonl"""
import sys, json; sys.argv, A = sys.argv[:1], sys.argv[1:]; sys.path.insert(0, 'programs/planets/src'); from joint import *
from multiprocessing import Pool
MS = {2910909931633597312: .513, 1071195187567668480: .425}
HALO = os.environ.get('TIS') == 'halo'     # TIS=halo: halo sample with its own calibration and host masses
if HALO: os.environ['SMP'] = 'halo'; from ucdbase import ustar, cat as hcat, FL; CATT = hcat(); CATT['mass'] = CATT.M
else: CATT = pd.read_parquet(O + 'cat.parquet')
def basis(J, P, e, ph):
    B = kcols(J.b, P, e, ph); z = np.zeros((J.m, 4))
    if J.hb is not None: H = kcols(J.hb, P, e, ph).reshape(4, -1, 4).mean(1); z[-2] = (H[0] - H[1]) / (J.hg[5] - J.hg[4]); z[-1] = (H[2] - H[3]) / (J.hg[5] - J.hg[4])
    return np.vstack([B, z])
def camp(T):
    A_, B, F_, G = T.T; s, d = np.arctan2(B - F_, A_ + G), np.arctan2(-B - F_, A_ - G); u, v = .5 * (A_ ** 2 + B ** 2 + F_ ** 2 + G ** 2), A_ * G - B * F_; a = np.sqrt(u + np.sqrt(np.maximum(u * u - v * v, 0))); return a, np.clip(v / a ** 2, -1, 1)
def one(s, n=60000, hg=True):
    try:
        for f in (('trhalo.parquet',) if HALO else ('tr25f.parquet', 'tr25m.parquet', 'trwd.parquet', 'trrv.parquet', 'trnp.parquet')):
            tr = pd.read_parquet(O + f, filters=[('sid', '==', s)])
            if len(tr): break
        r = CATT.loc[s]; M = MS.get(s, r.mass if r.mass == r.mass else .6); st = ustar(s, tr.reset_index(drop=True), r, floor=FL, clip=7.) if HALO else star(s, tr, r, hg=hgof(s) if hg else None); X, y, e0, m = st.aug(); J = Joint.__new__(Joint); J.b, J.m, J.hg = st.b, m, getattr(st, 'hg', None); J.hb = None if J.hg is None else hgframe(J.hg); plx = st.fit()[0][2]
        rng = np.random.default_rng(1); sc = 1.; box = [np.log(20), np.log(40000), 0, .95, 0, 1]; Q, _ = np.linalg.qr(X / e0[:, None]); yq = y / e0; yq = yq - Q @ (Q.T @ yq); c0 = yq @ yq
        for rd in range(5):
            N = n if rd < 4 else 3 * n; lp, ec, ph = rng.uniform(box[0], box[1], N), rng.uniform(box[2], box[3], N), rng.uniform(box[4], box[5], N); C = np.empty(N); T = np.empty((N, 4)); L = np.empty(N)
            Ls = np.empty((N, 4, 4))
            for i in range(N):
                W = basis(J, np.exp(lp[i]), ec[i], ph[i] % 1) / e0[:, None]; W -= Q @ (Q.T @ W); G = W.T @ W; G[np.diag_indices(4)] *= 1 + 1e-9; b = W.T @ yq; t = np.linalg.solve(G, b); C[i] = c0 - b @ t; T[i] = t; Ls[i] = np.linalg.inv(np.linalg.cholesky(G)); L[i] = -.5 * np.linalg.slogdet(G)[1]
            if rd == 0: pass
            sc = max(1., np.sqrt(C.min() / (st.n - st.np - 7))); K = 6; z = rng.normal(size=(N, K, 4)); TS = T[:, None] + sc * np.einsum('nkj,nji->nki', z, Ls); a, ci = camp(TS.reshape(-1, 4)); lw = np.repeat(-.5 * C / sc ** 2 + L, K) - 4 * np.log(a) - np.log(np.maximum(1 - ci ** 2, 1e-3)); w = np.exp(lw - lw.max()); wn = w.reshape(N, K).sum(1); k = wn > wn.max() * 1e-5
            if rd < 4:
                pd_ = lambda x, lo, hi: (max(lo, x[k].min() - .08 * np.ptp(x[k]) - 1e-4), min(hi, x[k].max() + .08 * np.ptp(x[k]) + 1e-4)); b1 = pd_(lp, box[0], box[1]); b2 = pd_(ec, box[2], box[3])
                # phase is cyclic: centre on the best value
                p0 = ph[np.argmax(wn)]; dp = (ph - p0 + .5) % 1 - .5; h = min(.5, 1.15 * np.abs(dp[k]).max() + 1e-3); box = [*b1, *b2, p0 - h, p0 + h]
        i = rng.choice(len(w), 8000, p=w / w.sum()); ess = w.sum() ** 2 / (w ** 2).sum(); P = np.exp(lp[i // K]); mm = np.array([mass(a[j], plx, p, M) / ME / 317.83 for j, p in zip(i, P)]); pc = lambda x: [float(q) for q in np.percentile(x, [2.5, 16, 50, 84, 97.5]).round(3)]
        o = dict(sid=int(s), M=round(float(M), 3), hg=J.hg is not None, n=int(st.n), ess=round(float(ess)), sc=round(float(sc), 2), c0=round(c0, 1), cmin=round(C.min(), 1), P=pc(P), e=pc(ec[i // K]), inc=pc(np.degrees(np.arccos(ci[i]))), a_uas=pc(1e3 * a[i]), m_MJ=pc(mm), planet=float((mm < 13).mean()), Pshort=float((P < 2000).mean()))
    except Exception as ex: o = dict(sid=int(s), err=repr(ex)[:200])
    print(json.dumps(o), flush=True); open(O + 'tis.jsonl', 'a').write(json.dumps(o) + '\n'); return o
if __name__ == '__main__':
    with Pool(int(os.environ.get('NP', 4))) as p: p.map(one, [int(x) for x in A], chunksize=1)
