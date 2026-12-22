"""Do my own eclipse times follow the three-body orbit? Slope of my shifts on the model shifts (1 = yes) for primaries and secondaries, and the same for an orbit from Gaia alone (no timing used)."""
import sys, pickle, numpy as np, pandas as pd
N = 'nodes/circumbinary-companion-tic-140659978/'; sys.path.insert(0, N); from threebody import model
p, s = pickle.load(open('data/planets/coord_tic.pkl', 'rb')); p, s = p[p.e < 60], s[s.e < 100]; J = pd.read_csv(N + 'data/posterior_joint.csv'); P0 = 9.440098
tp, ts = p.t.values, s.t.values; ep, es = np.hypot(p.e, 30).values, np.hypot(s.e, 40).values
def res(y, n, e, *c): A = np.column_stack([np.ones(len(n)), n]) / e[:, None]; f = lambda v: v / e - A @ np.linalg.lstsq(A, v / e, rcond=None)[0]; return [f(v) for v in (y, *c)]
def slope(q):
    e3 = np.hypot(q.ecosw, q.esinw); M1, M2 = q.Mbin * .95 / 1.65, q.Mbin * .7 / 1.65
    a, b = model([q.m3_msun, q.P_d, q.ecosw, q.esinw, q.tperi_btjd, q.ecosw_in, q.esinw_in, P0 + q['dP_1e-5d'] / 1e5, 0], M1, M2, tp, ts, q.i3_deg, q.dnode_100deg * 100)
    # model() returns the time from each supplied epoch to the eclipse: with T0 = 0 the result is modulo a linear ephemeris, so wrap and take out the line
    out = []
    for m, t, n, e in ((a, tp, p.n.values, ep), (b, ts, s.n.values, es)):
        v = (t + m) ; lin = np.polyfit(n, v, 1); v = (v - np.polyval(lin, n)) * 86400; y = (t - np.polyval(np.polyfit(n, t, 1), n)) * 86400
        Y, V = res(y, n, e, v); k = (V @ Y) / (V @ V); out += [k, 1 / np.sqrt(V @ V), Y @ Y, ((Y - V) ** 2).sum()]
    return out
if __name__ == '__main__':
    sys.path.insert(0, N); D = pd.read_csv(N + 'data/eclipse_times.csv'); T0 = D[D.eclipse == 'primary'].t_btjd.iloc[50]; R = []
    for _, q in J.sample(60, random_state=0).iterrows():
        e3 = 0; M = .95 / 1.65 * q.Mbin, .7 / 1.65 * q.Mbin
        a, b = model([q.m3_msun, q.P_d, q.ecosw, q.esinw, q.tperi_btjd, q.ecosw_in, q.esinw_in, P0 + q['dP_1e-5d'] / 1e5, T0 + q['dT_1e-3d'] / 1e3], *M, tp, ts, q.i3_deg, q.dnode_100deg * 100); r = []
        for m, t, n, e in ((a, tp, p.n.values, ep), (b, ts, s.n.values, es)):
            y = (t - T0 - P0 * n) * 86400; v = y + m * 86400; Y, V = res(y, n, e, v); r += [(V @ Y) / (V @ V), 1 / np.sqrt(V @ V), Y @ Y, ((Y - V) ** 2).sum()]
        R.append(r)
    R = pd.DataFrame(R, columns=['pri_slope', 'pri_err', 'pri_const', 'pri_model', 'sec_slope', 'sec_err', 'sec_const', 'sec_model']); print(len(p), len(s)); print(R.median().round(2)); print(R.quantile([.16, .84]).round(2))
