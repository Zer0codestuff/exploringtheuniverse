# HD 15249: a dark companion of about 1.45 solar masses, 75 parsecs away

HD 15249 (HIP 10978, Gaia DR4 4633684295458208128, G = 8.95, F8V) looks like an ordinary Sun-like star. Something unseen and heavier than the star itself is
swinging it around a 41-year orbit.

**Result.** The companion has **1.45 solar masses (95% interval 1.36 to 1.54)** and emits no light that Gaia can see. A single white dwarf cannot exceed about 1.38. The mass is
above that limit with a probability of 94%, and the only large uncertainty is the mass of the visible star.

**What it can be:** a neutron star, or a close pair in which at least one member is a white dwarf (two white dwarfs, or a white dwarf with a red dwarf below 0.3 solar masses).
These data cannot tell which.

Gaia DR4 gives no orbit, acceleration or companion mass for this star, only a poor single-star fit (RUWE 25).

![Left: orbit of the star with Gaia and Hipparcos positions. Middle: Gaia velocities. Right: companion mass against host mass.](figure1.png)

## Measured

| Quantity | Gaia astrometry + velocities | with Hipparcos |
|---|---|---|
| Period [yr] | 34 (28 to 41) | **40.7 (38.9 to 42.9)** |
| Eccentricity | 0.46 (0.41 to 0.51) | 0.51 (0.50 to 0.52) |
| Parallax [mas] | 13.29 (13.28 to 13.30) | 13.29 (13.28 to 13.30) |
| Astrometric mass function [solar masses] | 0.45 (0.38 to 0.53) | 0.517 (0.507 to 0.529) |
| Light test f (1 = dark) | 0.97 (0.89 to 1.00) | 0.98 (0.90 to 1.00) |

Intervals are 95%. The curvature of the path improves the fit by 245 in ln likelihood over a single star.

- **Hipparcos agrees.** Its position and proper motion from 1991 are four numbers that the Gaia orbit could have missed. They cost only 1.3 in ln likelihood.
- **The velocities agree.** Leaving them out gives the same mass function, 0.515.
- **No light, test 1.** Light from the companion would shrink the astrometric orbit relative to the velocity orbit. The ratio f is consistent with 1.
- **No light, test 2.** In 650 raw Gaia image windows, followed along the companion's predicted track (153 to 69 mas from the star), the flux is 0.0009 of the star. The same track rotated
  about the star gives 0.0017 +/- 0.0010. Artificial companions of 0.2% to 3.5% were recovered within 10%. The companion is more than 6.1 mag fainter (absolute G fainter than 10.7).

## Inferred: the mass

The orbit fixes one combination of the two masses. The companion's mass then follows from the host's:

| Assumed host mass | 0.85 | 0.91 | 0.98 | 1.05 | 1.08 |
|---|---|---|---|---|---|
| Dark companion | 1.36 | 1.40 | 1.45 | 1.50 | 1.52 |

Gaia DR4 lists 1.04 and 1.05 for the host from its colours, and 0.91 from its velocity spectra. I use 0.98 +/- 0.07. The companion drops below 1.38 only if the host is lighter than 0.88.
Any light from the companion would make it heavier, not lighter.

## Attempts to break it

- **Subsets.** Each field of view alone, odd and even transits, the first and second half of the mission, Hipparcos position alone, motion alone, and Hipparcos errors tripled:
  the dark mass moves by at most 3%.
- **Simulations.** 24 simulated systems on the same dates and scan angles returned the injected mass within 1 to 2%, both for 1.51 and for 1.22 solar masses.
- **Controls.** The same code gives normal masses for HD 200790 and HD 2098, in agreement with the DR4 mass table (1.1 and 0.6). An early version used the catalogue parallax and made both look like
  neutron stars. The parallax is now fitted together with the orbit.
- **Ordinary stars.** One normal star of 1.45 solar masses would outshine HD 15249, two of 0.72 would add more than 20% of its light. Neither is allowed.
- **Hot white dwarf.** GALEX sees only faint far-ultraviolet light (FUV 20.4, NUV 13.6), so there is no hot white dwarf.

## Why it matters, and what is not shown

The nearest published neutron-star candidate around a Sun-like star is HD 165353, at 77 pc with 1.40 solar masses and a 9.8-year orbit ([arXiv:2612.27051](https://arxiv.org/abs/2612.27051)).
HD 15249 is slightly nearer and heavier, and its orbit is four times longer.

- **A neutron star is not proven.** A hidden inner pair of white dwarfs fits as well, and would itself be a rare system close to the mass that ends in a supernova.
  A wide orbit with an eccentricity of 0.51 survives a neutron star's birth only if the birth kick was small.
- **The orbit is not closed.** Gaia covers 13% of it. The period rests on Hipparcos.
- **Novelty.** Searches for HD 15249, HIP 10978 and the Gaia number found only lists of stars with varying proper motion
  ([Kervella et al. 2022](https://doi.org/10.1051/0004-6361/202142146), [Brandt 2021](https://doi.org/10.3847/1538-4365/abf93c)). SIMBAD was offline, so its bibliography was not checked.

## Tests that would settle it

1. **One high-resolution spectrum:** the host's metallicity and mass to 3%, and barium or sodium left by a dying companion.
2. **A velocity in 2027:** 109.7 km/s predicted (109.3 to 110.7), against 103 to 104 at the end of 2019.
3. **Adaptive-optics imaging now:** the companion should be 223 to 231 mas away at position angle 273 to 274 deg. A white dwarf would appear roughly 9 to 11 mag fainter than the star. An empty image would favour a neutron star.

## Reproduce

`verify.py` downloads the public Gaia and Hipparcos data and repeats every headline number in about 4 minutes. `lib/orbit.py` holds the orbit model.
