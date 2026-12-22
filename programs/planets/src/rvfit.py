"""Joint Kepler fits (epochs + HG + RVs) for the cross-archive hits -> out/rvfit.parquet"""
import sys; sys.path.insert(0, 'programs/planets/src'); from rvblind import *
A25 = None
def mk(s, nmin=4):
    v = clean_rv(RVS[RVS.sid == s][['t', 'rv', 'e', 'ins']], nmin=nmin); f = 'tr25f.parquet' if s in IN25 else 'trrv.parquet'; tr = pd.read_parquet(O + f, filters=[('sid', '==', s)]); c = CAT.loc[s]; MG = c.G + 5 * np.log10(c.plx / 100); M = c.mG if np.isfinite(c.mG) else float(np.interp(MG, [2.5, 3.5, 4.5, 5.5, 6.5, 7.5, 8.5], [1.5, 1.2, 1.02, .88, .77, .67, .58])); return star(s, tr, c, hg=hgof(s)), v, M
RVS = pd.read_parquet(O + 'rvsky.parquet'); IN25 = set(pd.read_parquet(O + 'tr25f.parquet', columns=['sid']).sid)
def work(a):
    s, Ps = a
    try:
        st, v, M = mk(s); J = Joint(st, v, M, jv=3.); lin = v.t.values; best = None; dA0 = None
        for P0 in Ps:
            J.jv = {i: 3. for i in J.jv}; J.reweigh(); r = J.solve(P0, 6); ll = 2 * r.cost + np.log(v.e.values ** 2 + v.ins.map(J.jv).values ** 2).sum()
            if best is None or ll < best[0]: best = (ll, r, dict(J.jv))
        ll, r, J.jv = best; J.reweigh(); q = r.x; ra, rr = J.parts(q); K, aa = J.model(q, True)[2:]; 
        # each data set alone: chi2 without orbit against chi2 at the joint solution
        X, y, e, m = st.aug(); c0 = solve(X, y, e)[3]; c1 = solve(X, y - np.r_[J.model(q)[:J.nA]], e)[3]; I = pd.get_dummies(v.ins).values.astype(float); w = np.hypot(v.e.values, 3.); f = lambda z: solve(I, z, w)[3]; V = J.model(q, True)[1]
        return dict(sid=s, M=M, P=np.exp(q[0]), e=q[1] ** 2 + q[2] ** 2, inc=np.degrees(np.arccos(q[4])), m=np.exp(q[6]), K=K, a=1e3 * aa, da=c0 - c1, c1=c1 / st.n, dv=f(v.rv.values) - f(v.rv.values - V), v1=f(v.rv.values - V) / len(v), nrv=len(v), rms_a=1e3 * ra.std(), rms_v=rr.std(), rv0=v.rv.std(), jit=max(J.jv.values()))
    except Exception as ex: return dict(sid=s, err=repr(ex)[:100])
if __name__ == '__main__':
    from astropy.coordinates import SkyCoord; import astropy.units as u
    r = pd.read_parquet(O + 'rvblind_k.parquet'); r = r[(r.lft < -2.5) & (r.Sa > 4) & (r.Sr > 2) & (r.rms < 900) & ~r.known.str.contains('two:Orb|twos:Orb|SB|rv_')].copy(); e = pd.read_csv(O + 'nea.csv'); cc = CAT.loc[r.sid]
    i, sp, _ = SkyCoord(cc.ra.values.astype(float) * u.deg, cc.dec.values.astype(float) * u.deg).match_to_catalog_sky(SkyCoord(e.ra.values * u.deg, e.dec.values * u.deg)); r['nea'] = np.where(sp.arcsec < 90, e.pl_name.values[i], ''); print(len(r), (r.nea != '').sum(), flush=True)
    q = [(int(s), sorted({round(p), round(pa), round(pr)} | ({4000, 9000} if p > 2500 else set()))) for s, p, pa, pr in zip(r.sid, r.P, r.Pa, r.Pr)]
    with Pool(5) as p:
        L = []
        for x in p.imap_unordered(work, q): L.append(x); pd.DataFrame(L).to_parquet(O + 'rvfit_part.parquet')
    d = pd.DataFrame(L).merge(r[['sid', 'gj', 'G', 'plx', 'Sa', 'Sr', 'lft', 'lfa', 'lfr', 'known', 'nea', 'rms']], on='sid'); d.to_parquet(O + 'rvfit.parquet'); d = d[d.m < 80 * 318] if 'm' in d else d
    print(d.sort_values('m')[['sid', 'gj', 'nea', 'G', 'plx', 'M', 'P', 'e', 'inc', 'm', 'K', 'a', 'da', 'c1', 'dv', 'v1', 'nrv', 'rms_a', 'rv0', 'rms_v', 'Sa', 'Sr', 'lft', 'known']].round(1).to_string())
