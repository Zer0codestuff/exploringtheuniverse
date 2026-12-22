"""B1: birth density needed for the two-phase picture. Relaxation-driven expansion (Henon): r_h = r0 (1 + 1.5 zeta t / t_rh0)^(2/3), zeta = 0.1, constant mass; exposure = integral of the star-averaged density n dt over 12 Gyr. Star-averaged density = 2.1 x mean density inside r_h (Plummer).
t_rh = 0.138 N^0.5 r_h^1.5 / (m^0.5 G^0.5 ln(0.02 N)), m = 0.5 Msun (Spitzer; Heggie & Hut)."""
import sys, numpy as np; sys.path.insert(0, "programs/clusters/src"); import gctab as gt; from scipy.optimize import brentq
G = 4.30091e-3; m = .5
r = np.linspace(1e-4, 60, 400000); rho = (1 + r * r) ** -2.5; M = 4 * np.pi * r * r * rho; rh = 1.3048; f = (M * rho).sum() / M.sum() / ((M[r < rh]).sum() / (4 / 3 * np.pi * rh ** 3) / 1) * (r[1] - r[0]) ** 0; f = ((M * rho).sum() / M.sum()) / (M[r < rh].sum() * (r[1] - r[0]) / (4 / 3 * np.pi * rh ** 3)); print("star-averaged over half-mass density, Plummer: %.2f" % f)
def trh(M0, r0): N = M0 / m; return .138 * np.sqrt(N) * r0 ** 1.5 / (np.sqrt(m * G) * np.log(.02 * N)) * .9778e6
def expo(M0, r0, T=12e9, z=.1): n0 = f * (M0 / 2) / (4 / 3 * np.pi * r0 ** 3) / m; k = 1.5 * z / trh(M0, r0); return n0 * (1 - 1 / (1 + k * T)) / k
if __name__ == "__main__":
    for M0 in (1e5, 3e5, 1e6, 3e6):
        for X in (3e14, 5e14): r0 = brentq(lambda x: np.log(expo(M0, x) / X), .005, 50); print(f"M {M0:.0e}, X {X:.0e}: r_h < {r0:.2f} pc, density inside r_h {M0/2/(4/3*np.pi*r0**3):.1e} Msun/pc3, surface density {M0/(2*np.pi*(r0/1.3)**2):.1e} Msun/pc2, t_rh {trh(M0, r0)/1e6:.0f} Myr, M/r_h {M0/r0:.1e}, central dispersion {np.sqrt(G*M0/(6*r0/1.3048)):.0f} km/s")
    print("Cosmic Gems like, M 1e6, r_h 1.3 pc: X %.1e; M 3e6, 1.3 pc: %.1e" % (expo(1e6, 1.3), expo(3e6, 1.3))); t = gt.load().set_index("name")
    for n in ("NGC_104", "NGC_5139", "NGC_6397", "NGC_3201", "NGC_6809", "NGC_6362", "NGC_6838"): q = t.loc[n]; M0 = 10 ** q.lMini; r0 = brentq(lambda x: np.log(expo(M0, x) / 4e14), .005, 50); print(f"  {n:9s} initial mass {M0:.1e} (Baumgardt): birth r_h below {r0:.2f} pc, today {q.rhm:.1f}")
