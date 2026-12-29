"""Forecast only: Einstein's delay in ordinary double-lined binaries. The mass-weighted mean velocity of both stars is constant for Newton; relativity makes it redder at periastron by D (1 + e cos f)."""
import sys, numpy as np; sys.path.insert(0, "."); from gdr4.tap import tap
d = tap("select source_id, solution_type, period, eccentricity, eccentricity_error, semi_amplitude_primary as k1, semi_amplitude_primary_error as s1, semi_amplitude_secondary as k2, semi_amplitude_secondary_error as s2, rv_n_good_obs_primary as n1, rv_n_good_obs_secondary as n2, inclination, significance from gaiadr4.nss_two_body_orbit where semi_amplitude_secondary > 0"); print(d.solution_type.value_counts().to_dict())
d = d.dropna(subset=["k1", "k2", "s1", "s2", "eccentricity"]); d = d.astype({c: float for c in ("k1", "k2", "s1", "s2", "eccentricity", "period")}); c = 299792.458; q = d.k1 / (d.k1 + d.k2); e = d.eccentricity
D1 = e * d.k1 * (2 * d.k1 + d.k2) / c; D2 = e * d.k2 * (2 * d.k2 + d.k1) / c      # km/s, sin i = 1 (lower limit)
S = (1 - q) * D1 + q * D2; E = np.hypot((1 - q) * d.s1, q * d.s2)      # weights: masses m1 : m2 = k2 : k1
print("systems", len(d), "K1 median", d.k1.median(), "error of K1 median [km/s]", d.s1.median(), "transits", d.n1.median())
for lab, k in (("all", d.k1 > 0), ("P > 3 d", d.period > 3), ("P > 5 d, e > 0.05", (d.period > 5) & (e > .05)), ("P > 5 d, e > 0.05, K sum < 250", (d.period > 5) & (e > .05) & (d.k1 + d.k2 < 250))):
    r = (S / E)[k]; print(f"{lab}: {k.sum()} systems, signal median {1000 * S[k].median():.1f} m/s, 90% {1000 * S[k].quantile(.9):.0f}; significance of the sum {np.sqrt((r**2).sum()):.1f}; without the 1% best {np.sqrt((r[r < r.quantile(.99)]**2).sum()):.1f}")
