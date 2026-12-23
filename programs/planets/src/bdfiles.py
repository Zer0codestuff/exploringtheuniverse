"""file names of the bulk epoch files that hold the stars of the node's raw test"""
import sys, os; R = os.getcwd(); sys.path[:0] = [R + '/programs/planets/src', R, R + '/programs/dynamics', R + '/programs/allsky']; import pandas as pd, cdn, epimg_get as EG
EG.O = R + '/data/planets/win'; N = 'nodes/hidden-pair-of-brown-dwarfs/data/'; q = pd.read_csv(N + 'quiet_stars.csv').source_id.tolist(); A = [1635111852228375168, 5506586473673883648, 5832456603220277504, 2183807118443409536]; F = {s: k for k, l in cdn.plan(A) for s in l}; I = A + q; X = EG.findex(sorted({EG.region(i) for i in I})); r = []
for s in I:
    h = X.f[(X.lo.astype('int64') <= s) & (X.hi.astype('int64') >= s)].tolist(); r.append((s, F.get(s, ''), ' '.join(EG.HOST.replace('https://cdn.gea.esac.esa.int/', '') + x for x in h)))
d = pd.DataFrame(r, columns=['source_id', 'astrometry', 'image']); d['role'] = ['target'] + ['control'] * 3 + ['quiet'] * len(q); d.to_csv(N + 'files.csv', index=False); print(d.head(5).to_string()); print((d.image == '').sum(), d.image.str.count(' ').max())
