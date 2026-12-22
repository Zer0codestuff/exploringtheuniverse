"""Null for HD 9986: its RV orbit (K, P, e, phase fixed; orientation free) fitted to the epochs + HG of velocity-quiet control stars"""
import sys; sys.path.insert(0, 'programs/planets/src'); from rv2ast import *
QR = None
def go(a):
    s, qr = a
    try:
        st, v, M = mk(s)
        if st.hg is None: return None
        J = Joint(st, pd.DataFrame(dict(t=[-1., 0., 1.], rv=0., e=1., ins='x')), M, jv=1e7); n0 = J.null(); c, q = scan(J, qr, M, 36, 25); return dict(sid=s, plx=CAT.plx[s], G=CAT.G[s], n=st.n, single=n0, orbit=c, gain=n0 - c, a_min=1e3 * J.model(np.r_[qr[:4], 0., 0., np.log(float(tomass(np.exp(qr[4]), np.exp(qr[0]), qr[1] ** 2 + qr[2] ** 2, M, 1.)))], True)[3])
    except Exception as ex: return dict(sid=s, err=repr(ex)[:80])
if __name__ == '__main__':
    st, v, M = mk(2585856120791459584); qr = rvonly(v, 3089.)[0]; d = pd.read_csv('nodes/hd9986-jupiter-not-activity/data/controls.csv')
    with Pool(5) as p: R = pd.DataFrame([x for x in p.map(go, [(int(s), qr) for s in d.sid] + [(2585856120791459584, qr)], chunksize=4) if x])
    R.to_csv('nodes/hd9986-jupiter-not-activity/data/null_orbit.csv', index=False, float_format='%.6g'); me = R[R.sid == 2585856120791459584]; k = R[R.sid != 2585856120791459584]; print(me.to_string()); near = k[k.a_min > 80]; print(len(k), 'controls; gain percentiles 50/90/95/99/max', np.percentile(k.gain, [50, 90, 95, 99, 100]).round(1), '| similar expected amplitude', len(near), 'max', near.gain.max().round(1), '| >=', me.gain.iloc[0].round(1), (k.gain >= me.gain.iloc[0]).sum(), '; stars that reject the orbit (gain < 0): %.2f' % (k.gain < 0).mean()); print(k.sort_values('gain').tail(4).to_string())
