"""Frozen rule 6: verdict per class (type x period x significance, 13 to 80 M_J). R = lambda observed / lambda expected for real companions with the right period (injections)."""
import sys; sys.path.insert(0, 'programs/planets/src'); from orbmix import *
t = w[~w.old & w.m2.between(13, 80)]; R = []; J = I[(abs(np.log(I.Pf / I.P)) < .2) & I.mf.between(5, 150)]; Jy = Yj[Yj.mf.between(5, 150)]
for c in ('OA strict', 'OA loose', 'Orbital', 'Poorly'):
    for i in range(5):
        for j in range(5):
            u = t[(t.cls == c) & (t.pb == i) & (t.sb == j)]; v = use(u); n = len(v)
            if n < 10: continue
            l = J[(np.digitize(J.sg, SB) - 1 == j) & (np.digitize(J.Pf, PB) - 1 == i)]; l = l if len(l) >= 8 else J[np.digitize(J.sg, SB) - 1 == j]; e = np.average(l.al.clip(upper=2)); q = stack(v)[0] / e; R.append((c, '%d-%d' % (PB[i], min(PB[i + 1], 9999)), '%d-%d' % (SB[j], min(SB[j + 1], 999)), n, q[0], q[3], q[4], 'sound' if q[3] > .8 else 'unsafe' if q[4] < .6 else 'open'))
R = pd.DataFrame(R, columns='type P sig n R lo hi verdict'.split()).round(2); R.to_csv(O + 'orbverd.csv', index=False); print(R.to_string(index=False)); print(R.groupby('verdict').n.agg(['size', 'sum']))
