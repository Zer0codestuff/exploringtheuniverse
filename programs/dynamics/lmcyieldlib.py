"""Potentials shared by lmcyield.py and lmcmodel.py"""
import numpy as np, astropy.units as u; from astropy.coordinates import SkyCoord, Galactocentric
G = 4.30091e-6; KP = 1.02271e-3                                          # kpc, km/s, Msun; kpc/Myr per km/s
def acc(x): r = np.linalg.norm(x, axis=-1, keepdims=True); m = 1e12 / (np.log(1 + 13) - 13 / 14); return -G * (m * (np.log(1 + r / 20) - r / (20 + r)) + 6e10 * r**2 / (r + 3)**2) * x / r**3   # NFW 1e12 (c 13) + bulge and disc
def acl(d, M, a=12.): r = np.linalg.norm(d, axis=-1, keepdims=True) + 1e-3; return -G * M * d / r / (r + a)**2                     # Hernquist LMC
