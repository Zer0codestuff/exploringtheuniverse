"""Forecast only: weigh all matter near the Sun, dark included, by the Galactic tide on very wide pairs. The vertical tide 4 pi G rho z flattens the cloud of pair separations. Static (microcanonical) response; pair numbers from El-Badry et al. 2021, directions NOT read."""
import numpy as np; d = np.load("data/dynamics/prop/eb21_seps.npz"); s, R, t = d["s"], d["R"], d["t"]; G = 4.30e-3; rho = .10; M = 1.2      # pc, km/s, solar masses
r = np.linspace(1e-3, 6, 3000)[:, None]; c = np.linspace(0, 1, 400)[None]
def Q(k): w = r**2 * np.sqrt(np.clip(1 / r - .5 - k * r**2 * c**2 / 2, 0, None)) * (r < (1 / max(k, 1e-9))**(1 / 3)); return (w * (1.5 * c**2 - .5)).sum() / w.sum()
tot = 0
for lo, hi in ((5e3, 1e4), (1e4, 2e4), (2e4, 3e4), (3e4, 5e4), (5e4, 1e5), (1e5, 2e5)):
    for lab, m in (("R<0.1", (R < .1) & (s >= lo) & (s < hi)), ("all", (s >= lo) & (s < hi))):
        N = m.sum(); true = (1 - np.minimum(R[m], 1)).sum(); a = np.median(s[m]) / 206265; k = 4 * np.pi * rho * a**3 / M; q, dq = Q(k), (Q(k * 1.05) - Q(k * .95)) / .1; q2 = q / 2; e = .35 / np.sqrt(N); frac = true / N
        if lab == "R<0.1": tot += (dq / 2 * frac / e)**2
        print(f"{lo:.0f} to {hi:.0f} au {lab}: pairs {N}, true {true:.0f}, tide/pull {k:.4f}, flattening seen on the sky {q2 * frac:+.4f} +- {e:.4f}, error of the density {abs(e / (dq / 2 * frac + 1e-12)):.2f}")
print(f"density error from all bins with R < 0.1: {tot**-.5:.3f} (dark matter is about 0.1 of the total)")
