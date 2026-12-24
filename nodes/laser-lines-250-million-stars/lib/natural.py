"""Listed natural lines in vacuum [nm] inside 846 to 870 nm (from air wavelengths of the usual tables)."""
import numpy as np
AIR = dict(CaII=[849.802, 854.209, 866.214], Pa=[846.726, 850.249, 854.538, 859.839, 866.502], NI=[856.774, 859.400, 862.924, 865.589, 868.028, 868.340, 868.615],
           FeII=[849.008, 849.956, 852.7], fFeII=[861.695], fClII=[857.870], HeI=[858.2, 864.8, 865.3], FeI=[846.841, 851.407, 861.180, 862.160, 867.475, 868.862, 869.945],
           TiI=[846.847, 851.832, 854.8, 867.537, 868.298], SI=[869.46, 869.40], SiI=[855.678, 864.846], MgI=[], OI=[], MnI=[], AlI=[], CsI=[852.113])
def vac(air_nm):
    s = 1e3 / np.asarray(air_nm); n = 1 + 8.34254e-5 + 2.406147e-2 / (130 - s ** 2) + 1.5998e-4 / (38.9 - s ** 2)
    return np.asarray(air_nm) * n
LINES = np.array(sorted((vac(a), k) for k, v in AIR.items() for a in v), dtype=object)
W = LINES[:, 0].astype(float)
def nearest(w):
    w = np.atleast_1d(w); i = np.abs(w[:, None] - W[None]).argmin(1)
    return LINES[i, 1], w - W[i]
# the list as frozen at 15:02 (Ca II, Paschen, N I, Fe II, [Fe II], O I, He I, C I, Mg I); the rest of AIR was added after a look at the peaks
FROZEN = np.array(sorted([vac(a) for k in ("CaII", "Pa", "NI", "FeII", "fFeII", "HeI") for a in AIR[k]] + [float(vac(847.37))]))
