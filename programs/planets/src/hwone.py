import sys; sys.path.insert(0, 'nodes/heavy-white-dwarf-beside-red-dwarf'); import light as L, numpy as np, glob; G = L.grids()[0]
def rd(f): v = np.array([[float(x) for x in l.split()] for l in open(f) if l.strip() and l.strip()[0] != '#']); return v[np.argsort(v[:, 0])]
D = 'data/planets/hwd/one/'; at = lambda v, T, c: np.interp(np.log10(T), np.log10(v[:, 0]), v[:, c])
print('m T | radius | u g G BP FUV NUV of La Plata minus Montreal')
for m, n in ((1.10, '110'), (1.16, '116'), (1.23, '123'), (1.29, '129')):
    for c in ('HrichONe', 'Hrich_0.02'):
        v = rd(D + 'x_Hrichmodels/Hrich/0.02/' + n + c + '.dat')
        for T in (18000, 24000): w = L.wd(G, m, np.log10(T)); print(m, c, T, 'R %.5f' % at(v, T, 4), 'tcool %.2f (%.2f)' % (at(v, T, 2), 10 ** w['age'] / 1e9), [round(float(at(v, T, k) - w[b]), 3) for b, k in (('u', 8), ('g', 9), ('G', 5), ('BP', 6), ('RP', 7), ('FUV', 26), ('NUV', 27))])
a, b = rd(D + 'x_Hrichmodels/Hrich/0.02/129HrichONe.dat'), rd(D + 'x_relativistic/relativistic/ONe/t129_R.dat')
for f in sorted(glob.glob(D + 'x_relativistic/relativistic/*/*_R.dat')): v = rd(f); print(f.split('/')[-2:], v[:, 0].min().round(), v[:, 0].max().round(), 'u at 24000 %.3f R %.5f age %.2f' % tuple(at(v, 24000, k) for k in (8, 4, 2)))
print('Montreal 1.30, 1.32: u', [round(L.wd(G, m, np.log10(24000))['u'], 3) for m in (1.2, 1.25, 1.29, 1.3, 1.32, 1.33)])
