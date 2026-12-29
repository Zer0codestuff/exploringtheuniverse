# HD 15249: an invisible companion at the mass limit of white dwarfs, 75 parsecs away

HD 15249 (HIP 10978, Gaia DR4 4633684295458208128, G = 8.95, F8V) looks like an ordinary Sun-like star. Something unseen and heavier than the star itself is
swinging it around a 40-year orbit.

**Result.** The companion emits no light that Gaia can see and has **1.37 solar masses (95% interval 1.34 to 1.41)** if the star is as old as its fast motion through the Galaxy suggests,
or 1.42 (1.36 to 1.49) if its colours and spectra alone set its mass. The heaviest stable white dwarf has 1.37 to 1.38 solar masses, so the companion is **a neutron star candidate, an ultramassive
white dwarf or a hidden double white dwarf**. The probability that it exceeds 1.38 is 36% in the first case and 90% in the second.

**What the mass rests on.** Gaia alone covers 13% of the orbit and gives less: 1.27 (1.15 to 1.40), with 5% probability above 1.38 (1.32 and 21% with the second host mass). The higher value comes from
the older positions. Hipparcos (1991) gives it, and ground-based positions from 1973 to 2007 give the same without Hipparcos.

Gaia DR4 gives no orbit, acceleration or companion mass for this star, only a poor single-star fit (RUWE 25).

![Left: orbit of the star with Gaia, Hipparcos and older positions. Middle: Gaia velocities. Right: companion mass against host mass.](figure1.png)

## Measured

| Quantity | Gaia astrometry + velocities | + ground positions, no Hipparcos | + everything |
|---|---|---|---|
| Period [yr] | 34 (28 to 41) | 40 (36 to 44) | **40.4 (39.0 to 42.0)** |
| Eccentricity | 0.46 (0.41 to 0.51) | 0.51 (0.47 to 0.53) | 0.50 (0.50 to 0.51) |
| Astrometric mass function [solar masses] | 0.45 (0.38 to 0.53) | 0.51 (0.46 to 0.55) | **0.516 (0.507 to 0.525)** |
| Light test f (1 = dark) | 0.97 (0.89 to 1.00) | 0.98 (0.90 to 1.00) | 0.98 (0.90 to 1.00) |

Intervals are 95%. The parallax is 13.29 mas. The curvature of the Gaia path improves the fit by 245 in ln likelihood over a single star.

- **The orbit predicted a 1973 photograph.** I fitted the orbit to Gaia and Hipparcos, wrote down where the star should have been in earlier years, and only then looked at old catalogues:

| Source | Year | Error [mas] | Miss from the orbit (RA, Dec) [mas] | Miss from a straight line [mas] |
|---|---|---|---|---|
| SPM4 plates | 1972.8 | 35 | +37, +4 | **-325**, +1 |
| UCAC5 | 1998.6 | 22 | +2, +18 | +16, **+83** |
| SPM4 | 2007.0 | 20 | -2, +17 | -17, **+113** |

- **The velocities agree.** Leaving them out gives the same mass function, 0.515.
- **No light, test 1.** Light from the companion would shrink the astrometric orbit relative to the velocity orbit. The ratio f is consistent with 1.
- **No light, test 2.** In 650 raw Gaia image windows, followed along the companion's predicted track (149 to 67 mas from the star), the flux is 0.0009 of the star. The same track rotated
  about the star gives 0.0018 +/- 0.0011. Artificial companions of 0.2% to 3.5% were recovered within 10%. The companion is more than 6 mag fainter (absolute G fainter than 10.6).

## Inferred: the mass

The orbit fixes one combination of the two masses. The companion's mass then follows from the host's:

| Host mass | 0.82 | 0.87 | 0.94 | 0.98 | 1.05 |
|---|---|---|---|---|---|
| Dark companion | 1.34 | 1.37 | 1.42 | 1.45 | 1.49 |

- **Host from photometry and spectra:** 0.94 (0.85 to 1.04), from two model grids that agree to 0.01 (MIST and Dartmouth), with the parallax, B, V, J, H, Ks, the Gaia bands, Teff 6040 +/- 100 and
  [M/H] -0.25 +/- 0.13. The five DR4 metallicities run from -0.10 to -0.41, and this spread dominates the error.
- **Host with its motion:** 0.87 (0.82 to 0.93). The star moves at 98 km/s relative to its surroundings (U, V, W = 14, -74, -62 km/s), typical of the old thick disc. This favours an age near 9 Gyr and a lighter star.
  Its low alpha abundance (0.05 to 0.09) is not typical of the thick disc, so I give both values.
- **The limit.** General-relativistic models give 1.369 solar masses for an oxygen-neon core ([Althaus et al. 2022](https://arxiv.org/abs/2208.14144)) and 1.382 for a carbon-oxygen core
  ([Althaus et al. 2023](https://arxiv.org/abs/2306.05251)). Rotation or a different composition shifts this by a few hundredths.
- Any light from the companion would make it heavier, not lighter.

## Attempts to break it

- **Subsets.** Each field of view alone, odd and even transits, the first and second half of the mission, Hipparcos position alone, motion alone, and Hipparcos errors tripled:
  the dark mass moves by at most 3%.
- **Simulations.** 24 simulated systems on the same dates and scan angles returned the injected mass within 1 to 2%, both for 1.51 and for 1.22 solar masses.
- **Controls.** The same code gives normal masses for HD 200790 and HD 2098, in agreement with the DR4 mass table (1.1 and 0.6). An early version used the catalogue parallax and made both look like
  neutron stars. The parallax is now fitted together with the orbit.
- **Ordinary stars.** One normal star of 1.4 solar masses would outshine HD 15249, two of 0.7 would add more than 20% of its light. Neither is allowed.
- **Hot white dwarf.** GALEX sees only faint far-ultraviolet light (FUV 20.4, NUV 13.6), so there is no hot white dwarf.

## Context, and what is not shown

The nearest published neutron-star candidate around a Sun-like star is HD 165353, at 77 pc with 1.40 solar masses and a 9.8-year orbit ([arXiv:2612.27051](https://arxiv.org/abs/2612.27051)).
HD 15249 is at a similar distance, and its orbit is four times longer.

- **A neutron star is not proven,** and a single white dwarf at the very top of the mass range is not excluded. A hidden pair of white dwarfs, or a white dwarf with a red dwarf below 0.3 solar masses, also fits.
- **The orbit is not closed by Gaia.** The period rests on positions older than Gaia.
- **Old velocities would test the orbit directly.** It predicts 105 to 110 km/s from 1982 to 2002, against 98 in 2016. I found none: the star is not in the Geneva-Copenhagen, RAVE or GALAH DR3 catalogues, and the ESO archive lists no observation of it.
- **Novelty.** No mention of this star in the December 2026 papers on dark companions that I could read
  ([2612.21716](https://arxiv.org/abs/2612.21716), [2612.09075](https://arxiv.org/abs/2612.09075), [2612.15890](https://arxiv.org/abs/2612.15890), [2612.22381](https://arxiv.org/abs/2612.22381),
  [2611.36976](https://arxiv.org/abs/2611.36976)). The first has a separate data table of 549 systems, not included in its arXiv source, that I could not check. The star appears only in lists of stars with varying proper motion
  ([Kervella et al. 2022](https://doi.org/10.1051/0004-6361/202142146), [Brandt 2021](https://doi.org/10.3847/1538-4365/abf93c)). SIMBAD was offline. As of 29 December 2026 neither Zenodo nor Skydex has a report on this star (searched as HD 15249, HIP 10978 and by its Gaia number).

## Tests that would settle it

1. **One high-resolution spectrum:** the host's metallicity and mass to 3%, and barium or sodium left by a dying companion.
2. **A velocity in 2027:** 109.7 km/s predicted (109.3 to 110.7), against 103 to 104 at the end of 2019.
3. **Adaptive-optics imaging now:** the companion should be 215 to 231 mas away at position angle 273 to 274 deg. A white dwarf would appear roughly 9 to 11 mag fainter than the star. An empty image would favour a neutron star.

## Reproduce

`verify.py` downloads the public Gaia and Hipparcos data and repeats every headline number in about 4 minutes. `host.py` repeats the host mass from the two isochrone grids. `lib/orbit.py` holds the orbit model.
