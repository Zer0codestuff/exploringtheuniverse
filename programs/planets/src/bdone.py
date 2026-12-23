"""B2, one star: image width per transit against scan angle, time and orbit; free third light at a fixed place. usage: CLIST=win_bd bdone.py fit <source_id>"""
import sys; sid = int(sys.argv[2]); sys.path[:0] = ['programs/planets/src']; import candwin as cw; from candwin import *
if __name__ == '__main__':
    d = load(sid); v = visits(d); r = cw.L.loc[sid]; o = orbit(r); fl = np.median(d['A']); print('flux', fl, 'gates', np.bincount(d['g'])); D = proj(o, v.t.values, v.th.values); v['D'] = D; v['deg'] = np.degrees(v.th) % 180
    near = sorted(cw.REF, key=lambda s: 0)[:0]; pd.set_option('display.width', 200); print(v[['t', 'deg', 'fov', 'n', 'q', 'D']].assign(e=1 / np.sqrt(v.w)).round(2).to_string())
    for nm, X in dict(const=[np.ones(len(v))], orbit=[np.ones(len(v)), D ** 2], fixed=[np.ones(len(v)), np.sin(2 * v.th), np.cos(2 * v.th)], both=[np.ones(len(v)), D ** 2, np.sin(2 * v.th), np.cos(2 * v.th)]).items():
        X = np.column_stack(X); w = np.sqrt(v.w.values); k = np.ones(len(v), bool)
        for _ in range(4): b = np.linalg.lstsq(X[k] * w[k, None], v.q.values[k] * w[k], rcond=None)[0]; e = v.q.values - X @ b; s = 1.4826 * np.median(abs(e[k])); k = abs(e) < 5 * s
        print(nm, b.round(3), 'rms', round(e[k].std(), 1), 'mad', round(s, 1), k.sum())
