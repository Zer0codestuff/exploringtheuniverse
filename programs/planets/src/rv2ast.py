"""Astrometric test of an RV-only orbit. RV fixes P, e, w, phase, K; the epochs only choose cos i and Omega (mass follows from K and i). usage: rv2ast.py sid P0
Statistic: chi2 gain over the single star model. Null: same orbit with the phase slid by random amounts (orientation refitted every time)."""
import sys; sys.path.insert(0, 'programs/planets/src'); from rvfit import *
def rvonly(v, P0, n=40, seed=0, fixe=False):
    """returns best q=(lnP, h, k, M0, lnK) with jitter per instrument"""
    rng = np.random.default_rng(seed); I = pd.get_dummies(v.ins).values.astype(float); jit = {i: 3. for i in v.ins.unique()}; t = v.t.values
    def curve(q):
        P, ec = np.exp(q[0]) / 365.25, min(q[1] ** 2 + q[2] ** 2, .95); w = np.arctan2(q[1], q[2]); E = kepler(np.mod(2 * np.pi * t / P + q[3], 2 * np.pi), ec); nu = 2 * np.arctan2(np.sqrt(1 + ec) * np.sin(E / 2), np.sqrt(1 - ec) * np.cos(E / 2)); return np.exp(q[4]) * (np.cos(nu + w) + ec * np.cos(w))
    def res(q, e): r = v.rv.values - curve(q); X = I / e[:, None]; y = r / e; return y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
    b = None
    for it in range(4):
        e = np.hypot(v.e.values, v.ins.map(jit).values.astype(float)); L = []
        for k in range(n if it == 0 else 1):
            x0 = [np.log(P0) + rng.normal() * .05, rng.normal() * .2, rng.normal() * .2, rng.uniform(0, 6.28), np.log(v.rv.std() * 1.2)] if it == 0 else b.x
            r = least_squares(res, x0, args=(e,), x_scale=[.05, .2, .2, .5, .3], max_nfev=200); L.append(r)
        b = min(L, key=lambda r: r.cost); rr = res(b.x, e) * e
        for i in jit: k = (v.ins == i).values; jit[i] = float(np.sqrt(max((rr[k] ** 2).sum() / max(k.sum() - 1, 1) * len(v) / max(len(v) - 5, 1) - (v.e.values[k] ** 2).mean(), .25)))
    C = np.linalg.inv(b.jac.T @ b.jac); return b.x, C, jit, curve, rr
def tomass(K, P, e, M, si):
    """companion mass [ME] from K [m/s]"""
    m = np.full(np.shape(si), 1e-3)
    for _ in range(30): m = K / 28.4329 / 1. * np.sqrt(1 - e ** 2) * (M + m * MJS) ** (2 / 3) * (P / 365.25) ** (1 / 3) / si if False else K * np.sqrt(1 - e ** 2) / 28.4329 * (M + m * 9.546e-4) ** (2 / 3) * (P / 365.25) ** (1 / 3) / si
    return m * 317.83
def scan(J, qr, M, nO=36, ni=25):
    """best (cos i, Omega) for a given RV orbit; both signs of inclination"""
    P, e = np.exp(qr[0]), qr[1] ** 2 + qr[2] ** 2; K = np.exp(qr[4]); best = (1e99, None)
    for ci in np.r_[-np.cos(np.linspace(.12, np.pi / 2, ni))[:-1], np.cos(np.linspace(np.pi / 2, .12, ni))]:
        m = float(tomass(K, P, e, M, np.sqrt(1 - ci ** 2)))
        for Om in np.linspace(0, 2 * np.pi, nO, endpoint=False):
            q = np.r_[qr[:4], ci, Om, np.log(m)]; c = J.chi(q)
            if c < best[0]: best = (c, q)
    return best
if __name__ == '__main__':
    s, P0 = int(sys.argv[1]), float(sys.argv[2]); st, v, M = mk(s); M = float(sys.argv[3]) if len(sys.argv) > 3 else M; qr, C, jit, cv, rr = rvonly(v, P0); sd = np.sqrt(np.diag(C)); print(s, 'M %.2f' % M, 'RV only: P %.0f +- %.0f, e %.3f, K %.2f +- %.2f, rms %.2f of %.2f m/s, N %d, jit %s' % (np.exp(qr[0]), np.exp(qr[0]) * sd[0], qr[1] ** 2 + qr[2] ** 2, np.exp(qr[4]), np.exp(qr[4]) * sd[4], rr.std(), v.rv.std(), len(v), {k: round(x, 1) for k, x in jit.items()}))
    v0 = pd.DataFrame(dict(t=[-1., 0., 1.], rv=0., e=1., ins='x')); J = Joint(st, v0, M, jv=1e7); n0 = J.null(); c, q = scan(J, qr, M); print('astrometry: transits %d, HG %s, chi2 single star %.1f, with RV orbit %.1f (gain %.1f, 2 free parameters), i %.0f Om %.0f m %.0f ME = %.2f MJ, a %.0f uas' % (st.n, st.hg is not None, n0, c, n0 - c, np.degrees(np.arccos(q[4])), np.degrees(q[5]), np.exp(q[6]), np.exp(q[6]) / 317.83, 1e3 * J.model(q, True)[3]))
    X, y, e_, m = st.aug(); b = st.b; ac = np.column_stack([.5 * b.t ** 2 * np.sin(b.th), .5 * b.t ** 2 * np.cos(b.th)]); A = np.vstack([ac, np.zeros((m, 2))]); print('free acceleration alone gains %.1f (2 parameters)' % (n0 - solve(np.column_stack([X, A]), y, e_)[3]))
    ph = np.linspace(0, 2 * np.pi, 36, endpoint=False)[1:]; G = []
    for d in ph: q2 = qr.copy(); q2[3] += d; G.append(n0 - scan(J, q2, M, 24, 13)[0])
    G = np.array(G); print('gain vs phase offset (deg):', ' '.join('%d:%.0f' % (np.degrees(p), g) for p, g in zip(ph, G))); print('fraction of wrong phases as good: %.3f' % (np.mean(G >= n0 - c)))
