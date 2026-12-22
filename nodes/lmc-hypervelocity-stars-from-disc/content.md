# The fast blue stars leaving the Large Magellanic Cloud come from its disc, and no source is detected at its centre

In the northern sky the HVS Survey found 21 young stars that are fast enough to leave the Milky Way. [Han et al. (2025)](https://arxiv.org/abs/2502.00102) traced about half of them back to the Large Magellanic Cloud (LMC) and
concluded that a black hole of about 600,000 solar masses at its centre threw them out. A black hole that sent stars to the northern sky must also have filled the sky around the LMC with fast young stars. I looked for them with Gaia DR4.

**Result.** The fast stars are there, but they come from the whole disc. No source is detected at the centre. The black hole is not needed for most of the northern stars. It is not excluded either.

![Left: outward stars around the LMC. Middle: their directions against a disc and a central source. Right: the disc runaways carried to the northern sky.](figure1.png)

## What was measured

**The search.** Blue stars (G 12.5 to 19.5) 4 to 31 degrees from the LMC, with their motion relative to it. The background is the same field mirrored in Galactic latitude: same effect of the Sun's motion, same kind of halo, no LMC. A mask covers the Small Magellanic Cloud (SMC).

| | LMC field | Mirror field |
|---|---|---|
| Blue stars flying straight outward (within 20 deg), 240 to 600 km/s | **109** | 27 |
| With an SDSS-V velocity: orbit left the disc at more than 200 km/s | 15 of 31 | 1 of 28 |
| ... at more than 300 km/s | 8 | 1 |

Their mean parallax, -0.026 +/- 0.004 mas, is that of LMC stars (Gaia's zero point puts these at -0.03 to -0.04).

**The model.** Stars leave the disc, the centre or the SMC at a steady rate during the last 400 million years, move in the joint gravity of the Milky Way, LMC and SMC (the Milky Way moves too), and are then observed with the real DR4 errors. Ejection speeds are relative to the rotating disc, so rotation is not
counted in them. The amplitudes are fitted to the counts in distance, speed and direction.

**1. The stars point to the disc.** A source at the centre fits worse than the disc by 89 in -2 ln L. Mock data from the disc give 47 to 106, mock data from the centre -51 to -15. The size of the birthplace is measured too: the best exponential scale is 1.0 kpc; 0.5 and 0.3 kpc are worse by 19 and 68. The
crowding to the west and the emptiness to the south, which were not fitted, follow from the model (p = 0.5).

**2. Nothing is left for the centre.**

| Ejection speed at the centre | Found | 95% limit | Expected near the LMC if the centre made the 9.5 survey stars | The same, if it ejects only 2.5 to 4.2 solar masses |
|---|---|---|---|---|
| 500 to 1,200 km/s | 0 | 7 | 37 | 19 |
| 400 to 1,500, falling as v^-3 | 0 | 12 | 57 | 32 |
| 437 to 537 (the speed found by Han et al.) | 0 | 10 | 81 | 47 |
| 300 to 700 | 0 | 14 | 72 | 42 |

The survey sees only 2.5 to 4.2 solar masses; the first expectation adds the other masses with a normal mass function, the last column adds none. The chance that the small number of survey stars hides the difference is below 0.1%, or below 1% for the last column. Central stars added to mock data are recovered
(12 and 35 come back as 9 and 31).

**The weakest point is the centre itself.** Position and motion of the LMC are measured together, and published pairs differ. With Gaia's pair ([Luri et al. 2021](https://arxiv.org/abs/2012.01771)), and with the later mean of HST motions and stellar velocities, the numbers above hold. With the centre from
[HST motions alone](https://arxiv.org/abs/1305.4641), 1 degree away, the fit is as good but no longer empty: 8 central stars, a gain of only 0.4 in -2 ln L, and a limit of 20 against 37 expected. In that case a black hole could have made half of the survey stars, or all of them if it ejects only the
masses that the survey sees. With this centre the disc still supplies 4 to 5 of them. The 8 stars are not stable: a disc scale of 1.0 kpc leaves 0, an SMC mask of 14 degrees leaves 1. The limit stays at 18 to 20 in all these cases, so the data near the LMC cannot close this door.

**3. The disc runaways reach the northern sky.** Carried forward in the same model, they give the HVS Survey 5.0 stars (68%: 3.7 to 6.3; 95%: 2.7 to 7.7) out of the 9 to 10 that trace back to the LMC. The chance that the disc alone gives 9 or more is 10%. So the expected supply is about half of them, and the disc
could have made all of them only if the survey caught an upward fluctuation of about 1.5 sigma. Part of the rest may be stars that do not belong to the LMC.

## The arguments for the black hole, one by one

**The clump near Leo does not tell disc from centre.** Han et al. argued that the rotation of the disc would smear the clump. What sets its width is the ejection speed: they gave their disc stars 487 km/s.

| Source | Share of its survey stars in the 25 x 25 degree Leo box | ln L of the 21 sky positions above an even sky |
|---|---|---|
| Disc, speeds fitted near the LMC | 0.45 | 19.1 |
| Disc, 300 to 400 km/s | 0.47 | 19.7 |
| Centre, 300 to 400 km/s | 0.69 | 21.2 |
| Disc, 437 to 537 km/s | 0.20 | 12.6 |
| Centre, 437 to 537 km/s | 0.23 | 13.5 |

At equal speed the two differ by 1 to 1.5, always slightly in favour of the centre: no evidence either way. The clump and the velocities of the stars both prefer 300 to 400 km/s over 437 to 537 (velocities: p = 0.3 against 0.004).

**Star by star, with DR4 motions.** For each LMC star I compared how well its orbit fits a start at the centre and a start in the disc.

| HVS | 6 | 7 | 9 | 10 | 12 | 15 | 16 | 22 | 23 | 24 |
|---|---|---|---|---|---|---|---|---|---|---|
| ln(disc/centre) | +0.5 | -0.4 | -0.1 | +3.0 | +0.3 | +0.3 | +0.6 | +0.1 | -0.1 | +0.3 |
| p-value of the centre (test of Han et al.) | 0.69 | 0.10 | 0.90 | 0.035 | 0.97 | 0.18 | 0.22 | 0.97 | 0.52 | 0.33 |

Nine of the ten fit both. Only HVS 10 rejects the centre. The sum is +4.5 (+3.1 to +15.6 over the models), reached by 0.04% of mock sets from the centre and usual for the disc. I do not use this as proof: two thirds of it is one star, and any error of the orbit model pushes the same way.

**"Runaways of the Milky Way would swamp the survey."** That holds at about 500 km/s. Most ejections found here have 200 to 300 km/s: enough to leave the LMC, which itself moves at 320 km/s, but not the Milky Way. Scaled by star formation (3 to 10 times the LMC), the 300 to 400 km/s class adds 1 to 2 Milky Way stars to the survey. The class above 500 would
add 13 to 39, more than exist, so its fitted strength is too high or the LMC is special.

**HE 0437-5439** (HVS 3) left the LMC at more than 800 km/s and is not part of this argument. [Its orbit misses the centre by at least 2 degrees](https://skydex.org/seven-hypervelocity-stars-not-from-sgr-a-star) in an earlier DR4 study.

## What throws the stars out of the disc?

About 18 stars of 2 to 12 solar masses per million years leave at 200 to 300 km/s and 2.2 (1.1 to 3.4) above 300: one per 150 and one per 1,500 supernovae of the LMC. Speeds up to 300 km/s are certain. Speeds above 300 improve the fit by 8 in -2 ln L, those above 400 by 5 (about 9 stars, not significant); two stars with
measured velocities have 446 (432 to 459) and 431 (391 to 472) km/s. Measurement errors do not make them: 5.1% of the 200 to 300 km/s stars appear above 300, 4.7% without errors.

| Mechanism | Published limit | Verdict |
|---|---|---|
| Supernova in a close binary | [540 km/s for 3.5 solar masses, 320 km/s for 10, in extreme cases](https://arxiv.org/abs/1412.0657) | Can give 200 to 500 km/s; [under 1% of ejected companions pass 200 km/s](https://arxiv.org/abs/1807.05909). Plausible for the bulk, short for the fast ones, ruled out above 540 |
| Dynamical ejection in massive young clusters | [0.2 stars per cluster above 300 km/s, 0.02 above 450; 0.2 to 0.4 per million years in the whole Milky Way](https://arxiv.org/abs/1202.2356) | Too rare by a factor of 5 to 10 above 300 km/s, more if scaled to the smaller LMC |
| Encounter with a star above 100 solar masses in a cluster core | [300 to 400 km/s, in 1 to 4% of encounters](https://arxiv.org/abs/0903.0738) | Speed fits. R136 itself is too young (1 to 2 million years) for stars that left 10 to 100 million years ago; earlier clusters would be needed |
| Intermediate-mass black hole in a cluster | [typical 160 to 700 km/s, tail to 1,300](https://arxiv.org/abs/1808.07878) | Not ruled out. It would look like a disc source here, and its stars would point back to one cluster |

None is shown to work at the measured rate. This is the main open question of the disc explanation.

## How far the answer holds

| Changed | Range | Survey stars from the disc | Centre: limit / expected |
|---|---|---|---|
| Mass of the LMC | 1 to 2 x 10^11 solar masses | 4.7 to 5.7 | 7 / 35 |
| Mass of the Milky Way | 0.8 to 1.5 x 10^12 | 3.7 to 5.5 | 7 / 35 |
| Distance of the LMC, Sun's motion, LMC velocity | 49.1 to 50.1 kpc, three sets | 4.7 to 5.3 | 7 / 35 |
| Time since closest approach (follows from the above) | 46 to 62 million years | as above | as above |
| Position and motion of the LMC | three published pairs | 4.5 to 5.0 | 7 to **20** / 36 |
| Scale of the disc | 1.0 to 2.2 kpc | 4.3 to 5.3 | 6 to 9 / 35 |
| Only G < 18.5 (too bright for old halo stars of the LMC) | | 4.6 | 4 / 24 |
| Mask around the SMC | 7, 10, 14 degrees | 5.0 to 5.8 | 6 to 7 / 29 to 35 |

## Limits

- All limits assume a **steady rate**. A black hole that ejected stars 100 to 300 million years ago and has been quiet since would have fed the survey and left nothing near the LMC today.
- The stars are selected by colour and motion. Few have spectra, so single stars in the list may be foreground. The mirror field corrects the numbers, not the names.
- Which survey stars belong to the LMC is taken from [an earlier DR4 study](https://skydex.org/hvs-survey-lmc-origin-dr4) (9 in all its models, HVS 10 in three of four). Distances are uncertain by 12%.
- The survey's selection is simplified (footprint, brightness, 2.5 to 4.2 solar masses, unbound by its own escape speed curve). The Milky Way model has no bar and no wake of the LMC.
- **An earlier version of this analysis was wrong**: it paired one published LMC centre with the motion of another. That made ejections above 300 km/s look common and let HVS 7 reject the centre. The pairing rule above comes from that error.

**What would settle it:** velocities and spectra of the 109 outward stars. A black hole gives stars whose orbits meet in one point; clusters give several points; supernovae give the whole disc.

## Files

`verify.py` downloads everything again and prints each number above (`near`, `leo`, `single`, `velocity`, `range`). `outward_stars.csv`: the 109 stars. `velocity_stars.csv`: those with measured velocity above 300 km/s. `star_by_star.csv`, `range.csv`: the tables above in full. `survey_stars.csv`: velocities, masses and distances from
[Brown et al. (2014)](https://arxiv.org/abs/1401.7342) and Han et al. (2025). `lib/`: the orbit and population models.

Data: Gaia DR4 (ESA/Gaia/DPAC), SDSS-V DR20, dust map of Schlegel et al. (1998). [Boubert et al. (2017)](https://arxiv.org/abs/1704.01373) first proposed LMC runaways as hypervelocity stars, from a simulation.
