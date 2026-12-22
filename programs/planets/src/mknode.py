"""Export self-contained node data and figures: mknode.py outdir tag [tag...]"""
import sys, json, os; sys.path.insert(0, 'programs/planets/src'); from final import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
NAME = dict(hd9986='HD 9986', gj371='HD 85488 (GJ 371)', gj362='GJ 362', gj10840='GJ 10840')
def export(tag, out):
    st, v, M, P0, J, nov = make(tag); b = st.b; k = st.X.shape[1]; d = pd.DataFrame(dict(transit_id=b.tid.astype('int64'), t=b.t, scan_angle=b.th, parallax_factor=b.fw, w=st.y0, sigma=st.e0, fov=b.fov))
    for i in range(5, k): d[f'nuis{i - 4}'] = st.X[:, i]
    d.to_csv(f'{out}/data/{tag}_astrometry.csv', index=False, float_format='%.9g'); F = json.load(open(O + f'final_{tag}.json')); h = st.hg
    json.dump(dict(name=NAME[tag], source_id=str(S[tag][0]), M=M, parallax=float(st.fit()[0][2]), nuis_sigma=[float(1 / p) for p in st.prior[5:]], hg=None if h is None else [float(x) for x in h], posterior=F), open(f'{out}/data/{tag}_meta.json', 'w'), indent=1)
    if not nov: v.to_csv(f'{out}/data/{tag}_rv.csv', index=False, float_format='%.7g')
    return st, v, M, J, nov
def normal(st, J, q, nb):
    """2D normal points of the reflex motion: offsets per time window with the joint-fit linear model removed"""
    A = J.model(q, True)[0]; X, y, e, m = st.aug(); r = y - J.model(q)[:J.nA]; p = solve(X, r, e)[0]; res = (st.y0 - st.X @ p); t = st.b.t.values; g = pd.qcut(t, nb, labels=False); out = []
    for i in range(nb):
        k = g == i; B = np.column_stack([np.sin(st.b.th.values[k]), np.cos(st.b.th.values[k])]); c, C, _, _ = solve(B, res[k], st.e0[k]); out.append((t[k].mean(), *c, *np.sqrt(np.diag(C))))
    return np.array(out)
def fold(tag, out, fn, nb=8):
    """phase-folded figure for short periods"""
    st, v, M, J, nov = export(tag, out); z = np.load(O + f'final_{tag}.npz'); ch, q = z['ch'], z['q']; J.solve(np.exp(q[0]), 6); P = np.exp(q[0]) / 365.25; C1 = '#2a5caa'; f, ax = plt.subplots(1, 3, figsize=(13.8, 3.7)); F = np.linspace(0, 1, 300); T = F * P
    A = J.model(q)[:J.nA]; X, y, e, m = st.aug(); p = solve(X, y - A, e)[0]; res = st.y0 - st.X @ p; ph = np.mod(st.b.t.values / P, 1); g = np.floor(ph * nb).astype(int); keep = J.v; b0, hb = st.b, J.hb
    def path(x, T): J.b = pd.DataFrame(dict(t=np.r_[T, T], th=np.r_[np.full(len(T), np.pi / 2), np.zeros(len(T))])); J.hb = None; a = J.model(x, True)[0]; J.b = b0; J.hb = hb; return 1e3 * a[:len(T)], 1e3 * a[len(T):]
    for i, lab in enumerate(('East offset (µas)', 'North offset (µas)')):
        a = ax[i]; c = path(q, T)[i]; a.plot(F, c, color=C1, lw=1.8)
        for x in ch[:60]: a.plot(F, path(x, F * np.exp(x[0]) / 365.25)[i], color=C1, lw=.5, alpha=.12)
        for k in range(nb):
            w = g == k
            if w.sum() < 4: continue
            B = np.column_stack([np.sin(b0.th.values[w]), np.cos(b0.th.values[w])]); r0 = res[w] - J.model(q, True)[0][w]; o, C, _, _ = solve(B, r0, st.e0[w]); er = 1e3 * np.sqrt(C[i, i]); x0 = ph[w].mean()
            if er < 90: a.errorbar(x0, np.interp(x0, F, c) + 1e3 * o[i], er, fmt='o', color='k', ms=4, lw=1)
        a.set_xlabel('Orbital phase (P = %.1f d)' % (P * 365.25)); a.set_ylabel(lab); a.axhline(0, color='.8', lw=.8, zorder=0)
    a = ax[2]; ra, rr = J.parts(q); mv = J.model(q, True)[1]; J.v = pd.DataFrame(dict(t=T, rv=0., e=1., ins='x')); c = J.model(q, True)[1]; J.v = keep; a.plot(F, c, color=C1, lw=1.6); a.errorbar(np.mod(v.t.values / P, 1), mv + rr, np.hypot(v.e.values, 3.5), fmt='o', color='k', ms=4, lw=.8, label='HIRES 2008 to 2021'); a.legend(frameon=False, fontsize=8); a.set_xlabel('Orbital phase'); a.set_ylabel('Radial velocity (m/s)')
    for a in ax: a.spines[['top', 'right']].set_visible(False)
    f.suptitle(f'{NAME[tag]}: star motion with parallax and proper motion removed, and velocities', fontsize=10.5); f.tight_layout(); f.savefig(f'{out}/{fn}.png', dpi=150)
def fig(tag, out, nb, fn):
    st, v, M, J, nov = export(tag, out); z = np.load(O + f'final_{tag}.npz'); ch, q = z['ch'], z['q']; J.jv = {i: j for i, j in J.jv.items()}; n = 2 if nov else 3
    f, ax = plt.subplots(1, n, figsize=(4.6 * n, 3.7)); T = np.linspace(-3.1, 2.7, 400); C1, C2 = '#2a5caa', '#c8553d'
    def path(x, T): bb = pd.DataFrame(dict(t=np.r_[T, T], th=np.r_[np.full(len(T), np.pi / 2), np.zeros(len(T))])); s0 = st.b; J.b = bb; hb = J.hb; J.hb = None; A = J.model(x, True)[0]; J.b = s0; J.hb = hb; return 1e3 * A[:len(T)], 1e3 * A[len(T):]
    N = normal(st, J, q, nb)
    for i, (lab, a) in enumerate(zip(('East offset (µas)', 'North offset (µas)'), ax)):
        for x in ch[:60]: a.plot(2017.5 + T, path(x, T)[i], color=C1, lw=.5, alpha=.12)
        a.plot(2017.5 + T, path(q, T)[i], color=C1, lw=1.8); a.errorbar(2017.5 + N[:, 0], 1e3 * N[:, 1 + i], 1e3 * N[:, 3 + i], fmt='o', color='k', ms=4, lw=1, capsize=0); a.set_xlabel('Year'); a.set_ylabel(lab); a.axhline(0, color='.8', lw=.8, zorder=0)
    if not nov:
        a = ax[2]; jv = {}; 
        J.solve(np.exp(q[0]), 6); Tr = np.linspace(v.t.min() - .3, v.t.max() + .3, 1500); keep = J.v; mv = J.model(q, True)[1]; ra, rr = J.parts(q); J.v = pd.DataFrame(dict(t=Tr, rv=0., e=1., ins='x')); c = J.model(q, True)[1]; J.v = keep; a.plot(2017.5 + Tr, c, color=C1, lw=1.2)
        for i, (ins, mk_) in enumerate(zip(sorted(v.ins.unique()), 'osD^v')): k = (v.ins == ins).values; a.errorbar(2017.5 + v.t[k], (mv + rr)[k], np.hypot(v.e[k], J.jv[ins]), fmt=mk_, ms=3.5, lw=.7, color=['k', C2, '#7a9e3a', '#8a63a8', '#d29a2f'][i], label={'CLSj': 'HIRES (new)', 'CLSk': 'HIRES (old)', 'HIRES': 'HIRES', 'CARM': 'CARMENES', 'TKj': 'HIRES', 'TKk': 'HIRES (old)'}.get(ins, 'HARPS ' + ('post' if 'post' in ins else 'pre')))
        a.set_xlabel('Year'); a.set_ylabel('Radial velocity (m/s)'); a.legend(frameon=False, fontsize=7.5)
    for a in ax: a.spines[['top', 'right']].set_visible(False)
    f.suptitle(f'{NAME[tag]}: star motion with parallax and proper motion removed' + ('' if nov else ', and velocities'), fontsize=10.5); f.tight_layout(); f.savefig(f'{out}/{fn}.png', dpi=150)
if __name__ == '__main__':
    out = sys.argv[1]; os.makedirs(out + '/data', exist_ok=True)
    for i, tag in enumerate(sys.argv[2:]): fold(tag, out, f'figure{i + 1}') if tag == 'gj371' else fig(tag, out, 9 if tag != 'gj371' else 11, f'figure{i + 1}'); print(tag, 'ok')
