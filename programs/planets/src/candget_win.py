"""Raw windows of the list out/win_cand.csv (G < 16 from the bulk files, fainter by DataLink), 400 stars at a time -> data/planets/win/<id>.npz"""
import sys; src = open('programs/planets/src/winlight.py').read(); sys.argv = ['x', 'none', 'cand']; exec(src[:src.index("if act == 'get':")]); g = L.set_index('source_id').phot_g_mean_mag; I = [int(s) for s in L.source_id if not os.path.exists(f'{W}/{s}.npz')]; t = time.time(); print(len(I), 'to fetch', flush=True); f = [s for s in I if g.get(s, 0) >= 15.95]; b = [s for s in I if s not in set(f)]
for i in range(0, len(b), 400): getbulk(b[i:i + 400]); print('BULK', i + 400, 'of', len(b), sum(os.path.exists(f'{W}/{s}.npz') for s in b[i:i + 400]), f'{time.time() - t:.0f}s', flush=True)
with ThreadPoolExecutor(2) as ex: print('datalink', sum(ex.map(getdl, [f[i:i + 8] for i in range(0, len(f), 8)])))
print('GET DONE', f'{time.time() - t:.0f}s')
