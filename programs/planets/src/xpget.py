"""DR3 mean XP spectra (continuous coefficients) for the halo sample, halo candidates first -> data/planets/halo/xp/<k>.parquet (source_id, 110 coefficients and errors)"""
import requests, io, zipfile, os, time, numpy as np, pandas as pd; from concurrent.futures import ThreadPoolExecutor
D = 'data/planets/halo/xp/'; g = pd.read_parquet('data/planets/halo/host.parquet'); d = pd.read_pickle('programs/planets/out/halo_d.pkl'); h = g[g.cls.eq('halo')].source_id; c = d.index[d.det & d.cls.eq('halo')]; done = set()
for f in os.listdir(D): done |= set(pd.read_parquet(D + f, columns=['source_id']).source_id)
o = [1732989587058316800] + list(c) + list(h.sample(frac=1, random_state=1)); o = [x for x in dict.fromkeys(o) if x not in done]; P = [o[i:i + 50] for i in range(0, len(o), 50)]; A = lambda s: np.array(s.strip('()').split(','), float)
def go(p):
    for a in range(4):
        try:
            r = requests.post('https://gea.esac.esa.int/data-server/data', data=dict(ID=','.join(map(str, p)), FORMAT='csv', USE_ZIP_ALWAYS='true', RETRIEVAL_TYPE='XP_CONTINUOUS', DATA_STRUCTURE='DATAMODEL_GAIA', RELEASE='Gaia DR3'), timeout=500); z = zipfile.ZipFile(io.BytesIO(r.content)); x = pd.concat([pd.read_csv(z.open(n)) for n in z.namelist() if n.endswith('.csv')])
            C = np.array([np.r_[A(q.bp_coefficients), A(q.rp_coefficients)] for q in x.itertuples()]); E = np.array([np.r_[A(q.bp_coefficient_errors), A(q.rp_coefficient_errors)] for q in x.itertuples()]); u = pd.DataFrame(np.hstack([C, E]).astype('f4'), columns=[f'c{i}' for i in range(110)] + [f'e{i}' for i in range(110)]); u.insert(0, 'source_id', x.source_id.values); u.to_parquet(D + f'{p[0]}.parquet'); print(len(u), len(os.listdir(D)), flush=True); return
        except Exception as ex: time.sleep(5 * 2 ** a)
    print('fail', p[0], flush=True)
with ThreadPoolExecutor(5) as ex: list(ex.map(go, P))
print('DONE')
