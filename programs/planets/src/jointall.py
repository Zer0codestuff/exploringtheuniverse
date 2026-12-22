"""Astrometry-only orbit -> independent RV test, then joint fit, for one star with any public RVs: jointall.py sid P0[,P0...]"""
import sys; sys.path.insert(0, 'programs/planets/src'); from rvtest import *; import rvset
def one(s, P0s, trf='tr25f.parquet', slope=False, n=16):
    tr = pd.read_parquet(O + trf, filters=[('sid', '==', s)]); c = pd.read_parquet(O + 'cat.parquet').loc[s]; v = rvset.get(rvset.load(), s); st = star(s, tr, c, hg=hgof(s))
    print(s, 'M %.3f plx %.2f' % (c.mass, c.plx), 'RVs', {k.split(':')[0]: (len(g), round(g.rv.std(), 1), round(g.e.median(), 1), round(g.t.min(), 1), round(g.t.max(), 1)) for k, g in v.groupby('ins')}); best = None
    for P0 in P0s:
        J = Joint(st, v, c.mass, jv=3., slope=slope); r = J.solve(P0, n); ra, rr = J.parts(r.x); q = r.x; K, a = J.model(q, True)[2:]; ll = 2 * r.cost + sum(np.log(v.e.values ** 2 + v.ins.map(J.jv).values ** 2))
        print('  P0 %6.0f -> P %.1f e %.2f i %.0f m %.1f ME K %.2f a %.0f uas | -2lnL %.1f rms ast %.1f rv %.2f jit %s' % (P0, np.exp(q[0]), q[1] ** 2 + q[2] ** 2, np.degrees(np.arccos(q[4])), np.exp(q[6]), K, 1e3 * a, ll, 1e3 * ra.std(), rr.std(), {k.split(':')[0]: round(float(x), 1) for k, x in J.jv.items()}), flush=True)
        if best is None or ll < best[0]: best = (ll, J, r)
    return best
if __name__ == '__main__': one(int(sys.argv[1]), [float(x) for x in sys.argv[2].split(',')], slope=len(sys.argv) > 3)
