import re, sys; sys.path.insert(0, 'nodes/heavy-white-dwarf-beside-red-dwarf'); v = open('nodes/heavy-white-dwarf-beside-red-dwarf/verify.py').read(); a = v.index("print('4. MODELS')"); b = v.index("R1 = mcmc(")
import numpy as np, light as L; from scipy.optimize import brentq, minimize; rng = np.random.default_rng(1); PLX, EP, M1 = 6.0623, .035, .4204; A, EA = .8256, .0095; TT = dict(MG=15.8333 + 5 * np.log10(PLX / 100))
class o: pass
red, blue, x = o(), o(), o(); red.umag, red.gmag, blue.umag, blue.gmag, x.NUVmag, x.FUVmag = 18.129, 17.331, 18.323, 18.024, 17.32, 17.04; MG = TT['MG']; U = {'U': (18.065, 18.24), 'UVW2': (17.89, 18.38)}; GR = None
pc = lambda x, f='%.2f': (f + ' (68%% ' + f + ' to ' + f + ', 95%% ' + f + ' to ' + f + ')') % tuple(np.percentile(x, [50, 16, 84, 2.5, 97.5]))
exec(v[a:b]); c = v.index('TT = L.np.array'); exec(v[c:v.index("ages(R, 0, 'Montreal")])
for g in (0, 'ONe', 'CO'): ages(mcmc(30000, G=g), g, str(g))
