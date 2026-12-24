import re, sys; sys.path.insert(0, 'nodes/heavy-white-dwarf-beside-red-dwarf'); v = open('nodes/heavy-white-dwarf-beside-red-dwarf/verify.py').read(); a = v.index("print('4. MODELS')"); b = v.index("R1 = mcmc(orb=False)")
import numpy as np, light as L; from scipy.optimize import brentq, minimize; rng = np.random.default_rng(1); PLX, EP, M1 = 6.0623, .035, .4204; A, EA = .8256, .0095; TT = dict(MG=15.8333 + 5 * np.log10(PLX / 100))
class o: pass
red, blue, x = o(), o(), o(); red.umag, red.gmag, blue.umag, blue.gmag, x.NUVmag, x.FUVmag = 18.129, 17.331, 18.323, 18.024, 17.32, 17.04; MG = TT['MG']; U = {'U': (18.065, 18.24), 'UVW2': (17.89, 18.38)}; GR = None
pc = lambda x, f='%.2f': (f + ' (68%% ' + f + ' to ' + f + ', 95%% ' + f + ' to ' + f + ')') % tuple(np.percentile(x, [50, 16, 84, 2.5, 97.5]))
exec(v[a:b])
from multiprocessing import Pool
def run(a):
    global rng; g, orb, n = a; rng = np.random.default_rng(7); R = mcmc(n, G=g, orb=orb); i = R[:, -1].argmax(); return '%-5s %-14s mass %s T %s best lnL %.2f chi2 %.1f' % (g, 'light + orbit' if orb else 'light alone', pc(R[:, 0], '%.3f'), pc(10 ** R[:, 1], '%.0f'), R[:, -1].max(), -2 * lnl(R[i, :-1], G=g, orb=orb, chi=True))
with Pool(3) as p:
    for r in p.imap(run, [(g, orb, 26000) for g in (0, 'ONe', 'CO') for orb in (True, False)]): print(r, flush=True)
