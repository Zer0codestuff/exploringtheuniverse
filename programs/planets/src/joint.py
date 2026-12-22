"""Joint astrometry + RV Kepler fits. Nonlinear: lnP, h=sqrt(e)sin w, k=sqrt(e)cos w (star), mean anomaly at J2017.5, cos i, Omega, ln m.
Linear (projected out with priors): 5p motion, calibration nuisances, one RV offset per instrument, optional RV slope."""
import sys; sys.path.insert(0, 'programs/planets/src')
from blind import *
G_KMS = 29.784691829676934   # 2 pi AU / yr in km/s
def rv_carm(f):
    d = pd.read_csv('data/planets/rv/carm/' + f, usecols=['BJD', 'AVC', 'E_AVC'], on_bad_lines='skip'); d = d[np.isfinite(d.AVC) & (d.E_AVC < 15)]; return pd.DataFrame(dict(t=(d.BJD - 2457936.875) / 365.25, rv=d.AVC, e=d.E_AVC, ins='CARM'))
def rv_dace(sid, name=None):
    import rv; p = rv.D + f'{sid}.parquet'; d = pd.read_parquet(p) if os.path.exists(p) else rv.get(name)
    if not len(d) or 'rv' not in d: return None
    tm = d.rjd.astype(float) + 2400000; ins = d['ins_name'].astype(str) if 'ins_name' in d else pd.Series('x', index=d.index)
    o = pd.DataFrame(dict(t=(tm - 2457936.875) / 365.25, rv=d.rv.astype(float), e=d.rv_err.astype(float), ins=ins)); o = o[np.isfinite(o.rv) & (o.e > 0) & (o.e < 30)]
    return o.drop_duplicates(['t', 'ins'])
def clean_rv(v, nmin=8, nb=1.):
    """per-instrument median/MAD clip, nightly bins, unit m/s"""
    L = []
    for i, g in v.groupby('ins'):
        if len(g) < nmin: continue
        m = np.median(g.rv); s = 1.4826 * np.median(np.abs(g.rv - m)); g = g[np.abs(g.rv - m) < 6 * max(s, 1.)].copy(); g['n'] = np.round(g.t * 365.25 / nb); w = 1 / g.e ** 2
        a = g.assign(w=w, wt=w * g.t, wr=w * g.rv).groupby('n')[['w', 'wt', 'wr']].sum(); L.append(pd.DataFrame(dict(t=a.wt / a.w, rv=a.wr / a.w - m, e=np.sqrt(1 / a.w), ins=i)))
    return pd.concat(L, ignore_index=True).sort_values('t').reset_index(drop=True) if L else None
def hgframe(h):
    """orbit sampled over the Gaia EDR3 and Hipparcos windows, RA rows then Dec rows"""
    g = np.linspace(-1.2, 1.2, 9); q = np.linspace(-1.2, 1.2, 9); t = np.r_[h[5] + g, h[4] + q]; return pd.DataFrame(dict(t=np.r_[t, t], th=np.r_[np.full(18, np.pi / 2), np.zeros(18)]))
class Joint:
    def __init__(s, st, v, M, jv=2.0, slope=False, extra=None):
        s.st, s.v, s.M = st, v, M; X, y, e, m = st.aug(); s.m = m; s.hg = getattr(st, 'hg', None); s.hb = None if s.hg is None else hgframe(s.hg); s.nA = len(y); s.plx = st.fit()[0][2]
        I = pd.get_dummies(v.ins).values.astype(float); R = [I] + ([v.t.values[:, None]] if slope else []); R = np.column_stack(R + ([extra] if extra is not None else [])); s.jv = {i: jv for i in v.ins.unique()}
        s.X = np.block([[X, np.zeros((len(y), R.shape[1]))], [np.zeros((len(v), X.shape[1])), R]]); s.y = np.r_[y, v.rv.values]; s.eA = e; s.b = st.b; s.reweigh()
    def reweigh(s):
        e = np.r_[s.eA, np.hypot(s.v.e.values, s.v.ins.map(s.jv).values)]; s.e = e; s.Q, _ = np.linalg.qr(s.X / e[:, None]); s.yq = s.y / e; s.yq = s.yq - s.Q @ (s.Q.T @ s.yq)
    def model(s, q, split=False):
        P = np.exp(q[0]); ec = min(q[1] ** 2 + q[2] ** 2, .97); w = np.arctan2(q[1], q[2]); ci = np.clip(q[4], -1, 1); si = np.sqrt(1 - ci ** 2); Om = q[5]; m = np.exp(q[6]) * ME
        yr = P / 365.25; aAU = m / (s.M + m) * ((s.M + m) * yr ** 2) ** (1 / 3); a = aAU * s.plx; cw, sw, cO, sO = np.cos(w), np.sin(w), np.cos(Om), np.sin(Om)
        TI = a * np.array([cw * cO - sw * sO * ci, cw * sO + sw * cO * ci, -sw * cO - cw * sO * ci, -sw * sO + cw * cO * ci]); ph = -q[3] / (2 * np.pi); A = kcols(s.b, P, ec, ph) @ TI
        Ma = np.mod(2 * np.pi * s.v.t.values / yr + q[3], 2 * np.pi); E = kepler(Ma, ec); nu = 2 * np.arctan2(np.sqrt(1 + ec) * np.sin(E / 2), np.sqrt(1 - ec) * np.cos(E / 2)); K = 1e3 * G_KMS * aAU * si / yr / np.sqrt(1 - ec ** 2)
        V = K * (np.cos(nu + w) + ec * cw)
        if split: return A, V, K, a
        z = np.zeros(s.m)
        if s.hb is not None: d = (kcols(s.hb, P, ec, ph) @ TI).reshape(4, -1).mean(1); z[-2] = (d[0] - d[1]) / (s.hg[5] - s.hg[4]); z[-1] = (d[2] - d[3]) / (s.hg[5] - s.hg[4])
        return np.r_[A, z, V]
    def res(s, q): f = s.model(q) / s.e; return s.yq - (f - s.Q @ (s.Q.T @ f))
    def chi(s, q): return (s.res(q) ** 2).sum()
    def parts(s, q):
        p, *_ = np.linalg.lstsq(s.X / s.e[:, None], (s.y - s.model(q)) / s.e, rcond=None); r = (s.y - s.model(q) - s.X @ p); return r[:s.nA - s.m], r[s.nA:]
    def fit(s, P0, n=24, seed=0, emax_pen=None):
        rng = np.random.default_rng(seed); best = None
        for k in range(n):
            e0 = rng.uniform(0, .5); w0 = rng.uniform(0, 2 * np.pi); x0 = [np.log(P0) + rng.normal() * .05, np.sqrt(e0) * np.sin(w0), np.sqrt(e0) * np.cos(w0), rng.uniform(0, 2 * np.pi), rng.uniform(-.9, .9), rng.uniform(0, 2 * np.pi), np.log(rng.choice([10, 40, 150, 600]))]
            lo = [np.log(5), -.97, -.97, -50, -.9999, -50, np.log(.05)]; hi = [np.log(40000), .97, .97, 50, .9999, 50, np.log(3e5)]
            try: r = least_squares(s.res, x0, bounds=(lo, hi), x_scale=[.05, .3, .3, 1, .5, 1, .5], max_nfev=150)
            except Exception: continue
            if best is None or r.cost < best.cost: best = r
        return best
    def solve(s, P0, n=24):
        for _ in range(3):
            r = s.fit(P0, n if _ == 0 else 8, seed=_); ra, rv_ = s.parts(r.x)
            for i in s.jv:
                k = (s.v.ins == i).values; e2 = s.v.e.values[k] ** 2; s.jv[i] = np.sqrt(max((rv_[k] ** 2).mean() * len(rv_) / max(len(rv_) - 6, 1) - e2.mean(), .25))
            s.reweigh(); P0 = np.exp(r.x[0])
        return s.fit(P0, 12, seed=9)
    def null(s): return (s.yq ** 2).sum()
    def mcmc(s, x0, nstep=3000, nw=32, seed=0):
        import emcee; rng = np.random.default_rng(seed)
        def lp(q):
            ec = q[1] ** 2 + q[2] ** 2
            if ec > .95 or abs(q[4]) >= 1 or not np.log(5) < q[0] < np.log(40000) or not np.log(.05) < q[6] < np.log(3e5) or abs(q[3] - x0[3]) > 2 * np.pi or abs(q[5] - x0[5]) > np.pi: return -np.inf
            return -.5 * s.chi(q)                              # uniform in lnP, e, w, M0, cos i, Omega, ln m
        p = x0 + rng.normal(size=(nw, 7)) * [.002, .02, .02, .05, .03, .05, .03]; p[:, 4] = np.clip(p[:, 4], -.99, .99); S = emcee.EnsembleSampler(nw, 7, lp, moves=[(emcee.moves.DEMove(), .6), (emcee.moves.DESnookerMove(), .1), (emcee.moves.StretchMove(), .3)]); S.run_mcmc(p, nstep); return S.get_chain(discard=nstep // 3, thin=10, flat=True), S
def summary(c, plx, M):
    P = np.exp(c[:, 0]); e = c[:, 1] ** 2 + c[:, 2] ** 2; o = dict(P=P, e=e, inc=np.degrees(np.arccos(c[:, 4])), Om=np.degrees(c[:, 5]) % 360, m=np.exp(c[:, 6])); return {k: np.percentile(v, [16, 50, 84]) for k, v in o.items()}
