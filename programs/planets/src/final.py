"""Final joint posterior and robustness splits: final.py tag -> out/final_<tag>.json, out/final_<tag>.npz"""
import sys, json; sys.path.insert(0, 'programs/planets/src'); from rv2ast import *
S = dict(hd9986=(2585856120791459584, 1.02, 3089.), gj371=(3847128380281953664, .684, 401.), gj362=(1071195187567668480, .425, 1690.), gj10840=(2910909931633597312, .513, 2700.))
def make(tag, hg=True, mask=None, rv=True):
    s, M, P0 = S[tag]; st, v, _ = mk(s) if tag != 'gj10840' else (None, None, None)
    if st is None: tr = pd.read_parquet(O + 'tr25f.parquet', filters=[('sid', '==', s)]); st = star(s, tr, CAT.loc[s], hg=hgof(s))
    if not hg: st.hg = None
    if mask is not None: k = mask(st.b).values; st.b = st.b[k].reset_index(drop=True); st.y0, st.X, st.e0 = st.y0[k], st.X[k], st.e0[k]; st.n = k.sum()
    nov = v is None or not rv
    if nov: v = pd.DataFrame(dict(t=[-1., 0., 1.], rv=0., e=1., ins='x'))
    return st, v, M, P0, Joint(st, v, M, jv=1e7 if nov else 3.), nov
def best(J, v, P0s, nov, n=16):
    B = None
    for P0 in P0s:
        if nov: r = J.fit(P0, n); ll = 2 * r.cost
        else: J.jv = {i: 3. for i in J.jv}; J.reweigh(); r = J.solve(P0, n); ll = 2 * r.cost + np.log(v.e.values ** 2 + v.ins.map(J.jv).values.astype(float) ** 2).sum()
        if B is None or ll < B[0]: B = (ll, r, dict(J.jv))
    J.jv = B[2]; J.reweigh(); return B[1]
if __name__ == '__main__':
    tag = sys.argv[1]; nstep = int(sys.argv[2]); st, v, M, P0, J, nov = make(tag); r = best(J, v, (P0, P0 * .85, P0 * 1.2), nov); q = r.x; ra, rr = J.parts(q); nu = st.n - st.np - 7; sc = max(1., np.sqrt(((ra / J.eA[:st.n]) ** 2).sum() / nu)); n0 = J.null(); print(tag, 'best P %.1f chi2 gain %.1f rms %.1f uas %.2f m/s scale %.2f jit %s' % (np.exp(q[0]), n0 - J.chi(q), 1e3 * ra.std(), rr.std(), sc, J.jv), flush=True)
    J.eA = J.eA * sc; J.reweigh(); ch, Sm = J.mcmc(q, nstep, 36); tau = Sm.get_autocorr_time(quiet=True).max(); ch = ch[np.random.default_rng(0).permutation(len(ch))[:5000]]; rng = np.random.default_rng(1); f = 1 + .04 * rng.normal(size=len(ch)); X = [J.model(x, True)[2:] for x in ch]; P = np.exp(ch[:, 0]); e = ch[:, 1] ** 2 + ch[:, 2] ** 2; m = np.exp(ch[:, 6]) * f ** (2 / 3)
    d = dict(P=P, e=e, inc=np.degrees(np.arccos(ch[:, 4])), Om=np.degrees(ch[:, 5]) % 360, m_ME=m, m_MJ=m / 317.83, K=np.array([x[0] for x in X]), a_uas=1e3 * np.array([x[1] for x in X]), a_AU=(M * f * (P / 365.25) ** 2) ** (1 / 3)); o = {k: [float(z) for z in np.percentile(x, [2.5, 16, 50, 84, 97.5])] for k, x in d.items()}; o['meta'] = dict(tag=tag, sid=S[tag][0], M=M, tau=float(tau), nstep=nstep, scale=float(sc), gain=float(n0 - (2 * r.cost)), rms_uas=float(1e3 * ra.std()), rms_rv=float(rr.std()), n=int(st.n), nrv=0 if nov else len(v))
    json.dump(o, open(O + f'final_{tag}.json', 'w'), indent=1); np.savez(O + f'final_{tag}.npz', ch=ch, q=q, m=m)
    for k, x in o.items():
        if k != 'meta': print('  %-6s %.4g +%.2g -%.2g  [%.4g, %.4g]' % (k, x[2], x[3] - x[2], x[2] - x[1], x[0], x[4]))
    print('  tau', round(tau), 'of', nstep, flush=True)
    for lab, kw in dict(noHG=dict(hg=False), fov0=dict(mask=lambda b: b.fov == b.fov.min()), fov1=dict(mask=lambda b: b.fov == b.fov.max()), half1=dict(mask=lambda b: b.t < b.t.median()), half2=dict(mask=lambda b: b.t >= b.t.median()), astro_only=dict(rv=False)).items():
        if lab == 'astro_only' and nov: continue
        try:
            st2, v2, M_, _, J2, nv = make(tag, **kw); r2 = best(J2, v2, (np.exp(q[0]),), nv, 8); x = r2.x; J2.chi(x); print('  %-10s N %d P %.0f e %.2f i %.0f Om %.0f m %.0f ME a %.0f uas; chi2 gain at the joint orbit %.1f, own best %.1f' % (lab, st2.n, np.exp(x[0]), x[1] ** 2 + x[2] ** 2, np.degrees(np.arccos(x[4])), np.degrees(x[5]) % 360, np.exp(x[6]), 1e3 * J2.model(x, True)[3], J2.null() - J2.chi(q), J2.null() - J2.chi(x)), flush=True)
        except Exception as ex: print('  ', lab, repr(ex)[:90])
