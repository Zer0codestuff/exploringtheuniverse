import re; s = open('programs/planets/src/hwcentre.py').read(); s = s.replace('hwcentre2.txt', 'hwcentre3.txt'); exec(s[:s.index("say('rise of chi2")])
import pandas as pd; m = T2.mean(1); print('scatter between transits', T2.std(1)[::6].round(3)); pd.DataFrame(dict(offset_mas=DG, pull_mas=(m - m[::-1]) / 2)).round(4).to_csv('nodes/heavy-white-dwarf-beside-red-dwarf/data/centre_pull.csv', index=False); print(((m + m[::-1]) / 2)[::6].round(3))
def delta(D): return np.interp(D, DG, (m - m[::-1]) / 2)
for R0 in (40, 50, 60, 75, 90, 120, 200, 300): print(R0, min(gain(R0, np.radians(p), 0)[0] for p in range(0, 360, 15)))
