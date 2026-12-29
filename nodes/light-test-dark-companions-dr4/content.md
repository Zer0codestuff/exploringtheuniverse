# Infrared light and velocities confirm that most neutron star candidates of Gaia DR4 are dark, and show that eccentric dark companions start below neutron star masses

Gaia sees stars wobble around companions that it cannot see. The [GAMS catalogue](https://arxiv.org/abs/2612.15890) (Shahaf et al. 2026) lists 3,644 such companions within 2 kpc and with periods below 2,000 days. Of these, 482 are above 0.9 solar masses and 280 lie between 1.2 and 2.5, where neutron stars are.
GAMS also found that the orbits change at 0.9 solar masses: the median eccentricity jumps from 0.09 to 0.52. **That step is their discovery, not mine.** Their test for light uses Gaia's own colours, and they announce an infrared test for the future.

The infrared matters because of one impostor: **a white dwarf with a red dwarf at its side**. Beside a star of 0.9 solar masses it can look like a dark body of up to 0.96. It changes Gaia's colour by only 0.01 to 0.08 mag, but adds 0.05 to 0.2 mag in the infrared.

**Earlier work on single stars.** This node tests a group, but 27 of the 128 stars of the velocity test are also in reports on Skydex, some of them older. Three that matter here: 3722651565094601600 (TYC 901-644-1) was published by [Catalin](https://skydex.org/tyc-901-644-1-dark-companion-uv) on 21 December 2026 with 1.06 solar masses and a full velocity test. 3557553645007308800 and 5136025521527939072 are among the five [halo stars of Mathur](https://doi.org/10.5281/zenodo.25122327) (12 December). 5907341213417649280 and 2204857062397663872 are in triples reported by [@pharaouk](https://skydex.org/elg-67-gams-ms-compact-triples) (19 December); the second had been refitted before by Srivastava ([Zenodo](https://doi.org/10.5281/zenodo.24886962), 6 December). The test of the whole group, in the infrared and with velocities, is new as far as we found on arXiv, Zenodo and Skydex on 29 December 2026.

**Result 1. The neutron star range is dark.** Of the companions of 1.2 to 2.5 solar masses, 87% (80 to 92) or 96% are really dark, depending on the version of the test. A sample in which every companion is dark gives 95 to 97%. So about 240 to 270 of the 280 published ones are dark. That does not make them neutron stars: heavy white dwarfs and pairs of white dwarfs are dark too.

**Result 2. Between 0.7 and 1.1 solar masses a quarter to a third are not dark.** Lists of heavy white dwarfs made from Gaia alone contain them.

**Result 3. The orbits are right.** For 38 stars, velocities measure 0.999 +/- 0.006 of the amplitude that the positions predict for a dark companion.

**Result 4. The eccentric orbits begin below the neutron stars.** 89 companions of 0.95 to 1.2 solar masses are dark in both versions. Their mean eccentricity is 0.49, against 0.10 for ordinary white dwarfs.

![Share of really dark companions by mass, two versions of the test.](figure1.png)

## The light test

Take one star. Subtract the light of an assumed companion from its brightness in eight bands (Gaia G, BP, RP; 2MASS J, H, Ks; AllWISE W1, W2). Is the rest a normal single star? I compare four cases: a dark companion, one dwarf, two dwarfs of any masses, and a white dwarf with a dwarf. Each must also give the measured pull. "Normal" is set by 40,000 quiet stars from random places in the sky.

| Published companions [solar masses] | Stars with photometry | Dark, version A | Dark, version B |
|---|---|---|---|
| 0.55 to 0.70 (ordinary white dwarfs) | 1,608 | 85% (83 to 87) | 91% (89 to 93) |
| 0.70 to 0.80 | 175 | 68% (59 to 76) | 69% (59 to 79) |
| 0.80 to 0.90 | 57 | 76% (60 to 89) | 62% (45 to 75) |
| 0.90 to 1.00 | 59 | 67% (54 to 81) | 63% (46 to 80) |
| 1.00 to 1.10 | 66 | 74% (62 to 86) | 87% (74 to 97) |
| 1.10 to 1.20 | 51 | 81% (65 to 93) | 79% (65 to 91) |
| **1.20 to 1.40** | 162 | **86% (79 to 93)** | **96% (91 to 100)** |
| **1.40 to 2.50** | 98 | **88% (77 to 98)** | **96% (90 to 100)** |

Brackets are 95% ranges. Version A uses Gaia's metallicity and extinction for every star. Version B uses the observed colour, brightness, distance and height above the Galactic plane. I fixed A before I looked at any of these stars. **I added B afterwards**, as a check, so A is the planned result.

**Does the test work?** I gave quiet stars like the heavy hosts a made-up companion:

| Made-up sample | Found dark, A | Found dark, B |
|---|---|---|
| all dark | 97% | 95% |
| all white dwarf with a red dwarf of 0.3 to 0.6 solar masses | 15% | 12% |
| half and half | 63% | 65% |
| all white dwarf with a red dwarf of 0.12 to 0.3 | 50% | 57% |

So faint red dwarfs below about 0.25 solar masses slip through, and mixed samples come out about 0.13 too dark. Hosts lighter than 0.6 solar masses have a small offset in the zero point; that is why the ordinary white dwarfs reach 85 to 91% and not 95%.

Star by star, 212 of the 260 with photometry at 1.2 to 2.5 solar masses are dark in both versions (probability above 0.8), and one is dark in neither: Gaia DR4 5907341213417649280. This star has a red dwarf of its own at 3.1 arcsec (G = 18.9), whose light may be mixed into the infrared, so the test cannot decide here.

## Velocities

![Measured velocity amplitude against the one predicted from the positions.](figure2.png)

I fitted the raw positions again for all 259 stars brighter than G = 16 (213 heavy, 46 ordinary), without velocities. 249 fits agree with DR4, with a typical difference of 0.01 in eccentricity. Each orbit predicts the whole velocity curve: period, phase, shape and size. Only the sign is open, because positions do not tell which half of the orbit approaches us.
If the companion shines, the light centre moves less than the star, and the measured amplitude comes out **larger** than the prediction. Gaia's epoch velocities of 128 stars test this.

| Stars that decide alone, prediction better than 10% | Number | Measured / predicted | Median eccentricity |
|---|---|---|---|
| all | 38 | **0.999 +/- 0.006** | 0.30 |
| 1.2 to 2.5 solar masses | 25 | 0.999 +/- 0.006 | 0.39 |
| 0.8 to 1.2 solar masses | 6 | 0.97 +/- 0.02 | 0.29 |
| eccentricity above 0.3 | 19 | 1.01 +/- 0.01 | 0.59 |

- **No orbit is refuted by a bright star.** One is doubtful: 6752708562445074560 (1.32 solar masses, 33 days) should show 15 +/- 6 km/s and shows 1 +/- 1. A nearly face-on orbit could explain it. A [later study of 314,149 orbits](https://skydex.org/gaia-dr4-substellar-orbits-velocity-test) (27 December 2026) independently counts it as failed.
- **The eccentric ones below 1.2 solar masses are mostly faint.** Only two with periods above 0.3 years decide alone. The best is 3722651565094601600: 1.08 solar masses, 4.8 years, eccentricity 0.77, ratio 0.97 +/- 0.03. Catalin had published this star two days earlier (1.06, same orbit) and found more: its ultraviolet light is too strong for one white dwarf of this mass. Two white dwarfs of 1.13 to 1.18 solar masses together are possible. It is therefore a poor example of a single heavy body.
- **Together the faint ones agree too.** The eight eccentric companions of 0.8 to 1.2 solar masses that do not decide alone share a ratio of 1.0 (0.9 to 1.1), with a gain in ln likelihood of 13 over no motion. The same velocities against the orbits of other stars of the group give no gain (-32, -13, 0).
- Epoch velocities of faint stars are full of false values, hundreds of km/s off. The fit includes a free share of them.

The orbits of the SB1 type in DR4 already used the velocities. My predictions do not.

## Eccentricities

| Dark in both versions [solar masses] | Number | Mean eccentricity | Share below 0.15 |
|---|---|---|---|
| 0.55 to 0.75 | 970 | 0.10 | 83% |
| 0.80 to 0.95 | 34 | 0.32 | 35% |
| **0.95 to 1.20** | **89** | **0.49** | **12%** |
| 1.20 to 1.40 | 132 | 0.45 | 16% |
| 1.40 to 2.50 | 80 | 0.57 | 1% |

Attempts to break the 0.95 to 1.20 row:
- **Ordinary white dwarfs with an overestimated pull?** 55 of the 89 pull harder than a white dwarf of 0.80 solar masses by more than 3 sigma. Their mean eccentricity is still 0.44 (p = 5e-5, the smallest value 20,000 permutations can give, with period and host mass matched). Measurement errors should lift 1.6 of 1,586 ordinary ones above 0.95 solar masses, or 15 if all errors are twice as large.
- **Selection?** I put dark companions of 0.62, 1.05 and 1.30 solar masses with the **same** flat eccentricities on the real scans and applied the cuts of the catalogue. They come out with means of 0.48, 0.42 and 0.44. The cuts remove eccentric orbits, a little more of them for heavy companions. So selection hides part of the difference and does not make it.
- **Wrong orbits?** See the velocities, and my own fits: 0.441 against 0.444 in DR4 for the 44 bright ones.

## What it means

**Measured:** at periods of 2 to 5.5 years, dark companions of 0.95 to 1.2 solar masses have the same eccentricities (mean 0.55, 64 stars) as those of 1.2 to 1.4 (0.54) and 1.4 to 2.5 (0.61). A test for a difference finds none (p = 0.56 and 0.26). The [lightest neutron star with a precise mass has 1.17](https://arxiv.org/abs/1509.08805), and 18 of the 89 are below that by 2 sigma, with a mean of 0.43. So the eccentric group does not begin where neutron stars begin.

**One test between origins.** Three ideas are on the table: light neutron stars with a kick, heavy white dwarfs with a kick, and white dwarf pairs in triple stars that merged (named by GAMS as well). A gentle merger would leave the outer orbit as it was born. Then these orbits should look like those of ordinary double stars. They do not: luminous companions at the same periods within 350 pc have a mean of 0.43 (1,324 stars; p = 4e-8), and outer orbits of triples should be rounder still.
So either something raised the eccentricity, or stars of 5 to 8 solar masses are born with more eccentric partners than Sun-like stars. I cannot decide between these. Gaia masses alone do not tell a white dwarf from a neutron star.

**A first look at the hosts.** A white dwarf's parent star makes barium and can leave some on its companion; a neutron star's parent does not. The GALAH survey has clean spectra of five hosts of companions of 1.15 to 1.35 solar masses. None has extra barium: the mean is +0.07 +/- 0.04 dex against similar field dwarfs, where barium stars have +0.3 or more. That fits neutron stars but does not prove them, because the heavy parents of heavy white dwarfs are expected to make less barium than lighter ones.
Clear barium in a host at 0.95 to 1.2 solar masses would settle that case for a white dwarf. 16 of the 89 hosts are brighter than G = 14.5.

## Limits

- "Dark" includes two white dwarfs in a tight pair. The light test cannot see them.
- An unrelated faint star within about 2 arcsec can add infrared light. This makes the dark shares lower limits.
- Stars with a neighbour within about 6 arcsec often have no usable infrared photometry (41% of those with a bound neighbour at 3 to 6 arcsec, against 7% of the others). The list must not be used to count third stars.
- Host masses come from GAMS. The pull does not depend on them, the companion masses do.
- The own fits and velocities cover bright stars. Faint ones rest on DR4 orbits and the light test.
- 293 of the 3,644 published stars have no usable infrared photometry.

## Data

`gams_light.csv.gz` is the list to use: every published star with its photometry and both probabilities (`p_dark_A`, `p_dark_B`). Below 0.7 solar masses they are likelihoods without the group correction. `velocity_results.csv` has the velocity test for each star, `own_orbits.csv` the fits, `selection.csv.gz` the injections.
`verify.py` downloads the published sample and the photometry of 1,082 stars again, repeats the light test in both versions, and recomputes the numbers above (about 15 minutes). Sources: [GAMS TAP service](https://gams-triage.org/), Gaia DR4, [GALAH DR4](https://datacentral.org.au/), [IRSA](https://irsa.ipac.caltech.edu/) (2MASS, AllWISE), and the dwarf sequence of E. Mamajek with masses adjusted to Gaia DR4 binaries.
