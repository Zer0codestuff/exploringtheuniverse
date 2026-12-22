"""Pixel-level test for a luminous companion at 20 to 500 mas: DR4 epoch images fitted with the empirical LSF and code of Marquart 2026 (arXiv:2612.32202, Zenodo 25374000), run unmodified in data/planets/pairs.
For each star: the best pair against a single star, the q-value of the published detection rule, and injections of companions into the same pixels. -> out/pairs.json, out/pairs_inj.parquet"""
import sys, os, re, json, subprocess, numpy as np, pandas as pd; from multiprocessing.pool import ThreadPool
R = os.path.abspath('.'); W = R + '/data/planets/pairs/'; C = W + 'code/gaia/'; PY = R + '/.venv/bin/python'; O = R + '/programs/planets/out/'; env = dict(os.environ, GAIA_RELEASE_LSF=W + 'gaia_dr4_pairs_c85a558/lsf', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
sys.path.insert(0, C + 'scripts'); import qvalue as QV; QM = QV.load(W + 'gaia_dr4_pairs_c85a558/catalogue/qmap.npz') if os.path.exists(W + 'gaia_dr4_pairs_c85a558/catalogue/qmap.npz') else None
S = {2585856120791459584: ('HD 9986', 6.635, .80), 3847128380281953664: ('GJ 371', 8.441, 1.458), 1071195187567668480: ('GJ 362', 10.112, 2.579), 2910909931633597312: ('GJ 10840', 9.820, 2.401), 5694679412448070528: ('GJ 11200', 10.619, 2.270), 4725889546721486976: ('GJ 10366', 12.632, 3.421), 2091272352980851456: ('GJ 4067', 11.98, 2.68), 62948174562535808: ('GJ 140 B', 10.82, 2.28), 6476864837612387584: ('GJ 13056 A', 11.68, 2.38), 1928108370769224576: ('GJ 13305 A', 11.86, 2.58), 1071194431653425280: ('GJ 360 control', 9.574, 2.396)}
def fit(s, extra, tag):
    n, G, col = S[s]; td = 'data/epoch_image/templates_all' if G < 11 else 'data/epoch_image/templates_faint_all'
    r = subprocess.run([PY, 'scripts/joint_fit.py', W + f'img/{s}.parquet', td, '--cached-colour', f'{s},{col}', '--noplot', '--wide', '--output-dir', W + f'fit/{tag}'] + [x if x != 'TD' else td for x in extra], cwd=C, env=env, capture_output=True, text=True).stdout
    m = re.search(r'chi2: single ([\d.]+), pair ([\d.]+).*?dof (\d+), chi2/dof ([\d.]+)', r); w = re.search(r'(\d+) windows, (\d+) transits', r); f = re.search(r'\bf\s+=\s+([\d.]+) ± (\S+)', r); p = re.search(r'rho = ([\d.]+) ± (\S+) mas, PA = ([\d.]+)', r)
    if not m: return dict(err=r[-200:])
    nw = int(w[1]); d = dict(win=nw, tr=int(w[2]), c0=float(m[1]), c1=float(m[2]), rdof=float(m[4]), dw=(float(m[1]) - float(m[2])) / nw, f=float(f[1]), rho=float(p[1]), erho=p[2], pa=float(p[3])); d['q'] = float(np.atleast_1d(QV.qvalues(QM, np.array([G]), np.array([d['rho']]), np.array([d['f']]), np.array([d['dw']])))[0]) if QM is not None else None; return d
if __name__ == '__main__':
    if 'fetch' in sys.argv:
        for s in S:
            if not os.path.exists(W + f'img/{s}.parquet'): subprocess.run([PY, 'scripts/dza.py', 'EpochImage', W + 'img', str(s)], cwd=C, env=env, capture_output=True)
        sys.exit()
    ok = [s for s in S if os.path.exists(W + f'img/{s}.parquet')]; res = {S[s][0]: fit(s, [], f'base') for s in ok}; json.dump(res, open(O + 'pairs.json', 'w'), indent=1)
    for k, v in res.items(): print(k, v, flush=True)
    rng = np.random.default_rng(5); J = [(s, rho, f, rng.uniform(0, 2 * np.pi), i) for s in ok[:4] for i, (rho, f) in enumerate([(a, b) for a in (45, 58, 100, 221, 284) for b in (.999, .3, .1, .03)])]
    J.sort(key=lambda a: (a[2] < .2, a[1]))
    def inj(a): s, rho, f, pa, i = a; d = fit(s, ['--inject', f'{rho * np.sin(pa):.2f}', f'{rho * np.cos(pa):.2f}', '0', '0', str(f), 'TD'], f'inj{i}'); return dict(star=S[s][0], rho_in=rho, f_in=f, **d)
    with ThreadPool(3) as p: L = p.map(inj, J, chunksize=1)
    L = pd.DataFrame(L); L.to_parquet(O + 'pairs_inj.parquet'); L['det'] = (L.q < .01) & (abs(L.rho / L.rho_in - 1) < .3); print(L.pivot_table(index=['star', 'f_in'], columns='rho_in', values='dw').round(1).to_string()); print(L.pivot_table(index=['star', 'f_in'], columns='rho_in', values='det').to_string())
