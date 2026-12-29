# Most fast blue stars leaving the Large Magellanic Cloud come from its disc, and no source is detected at its centre

In the northern sky the HVS Survey found 21 young stars that are fast enough to leave the Milky Way. [Han et al. (2025)](https://arxiv.org/abs/2502.00102) traced about half of them back to the Large Magellanic Cloud (LMC) and
concluded that a black hole of about 600,000 solar masses at its centre threw them out. A black hole that sent stars to the northern sky must also have filled the sky around the LMC with fast young stars. I looked for them with Gaia DR4.

**Result.** Young stars do leave the LMC at high speed, but from its whole disc (and part of those seen around it come from the neighbouring Small Magellanic Cloud). The stars above 400 km/s that a steadily active black hole must also send here are missing. The black hole is not needed for most of the northern stars. It is not excluded either. (A direct search by [J. Eckert](https://doi.org/10.5281/zenodo.25416360), 19 December 2026, with the motions of stars near the centre, allows up to 780,000 solar masses at Gaia's centre, so it does not exclude 600,000 either.)

![Left: outward stars around the LMC. Middle: fast outward stars against the number a black hole needs. Right: directions of the slower stars against a disc and a central source.](figure1.png)

## What was measured

**The search.** Blue stars (G 12.5 to 19.5) 4 to 31 degrees from the LMC, with their motion relative to it. The background is the same field mirrored in Galactic latitude: same effect of the Sun's motion, same kind of halo, no LMC. It is scaled at each speed with the stars that do not move outward. A mask covers the Small Magellanic
Cloud (SMC).

**1. The fast stars are missing.** A star thrown out of the centre faster than 400 km/s leaves almost straight outward, wherever exactly the centre is. So it is enough to count stars above 400 km/s that move within 10 degrees of straight outward.

| Centre and motion of the LMC | Seen | Background | 95% limit on the rest | Needed if the centre made the 9.5 survey stars | The same, if it ejects only 2.5 to 4.2 solar masses |
|---|---|---|---|---|---|
| [Gaia](https://arxiv.org/abs/2012.01771) | 18 | 16.5 | 13 | 24 to 29 (p = 0.002 to 0.005) | 12 to 15 (p = 0.03 to 0.06) |
| [HST motions and stellar velocities](https://arxiv.org/abs/1305.4641) | 17 | 17.7 | 11 | 26 to 32 (p = 0.001 to 0.002) | 14 to 17 (p = 0.01 to 0.02) |
| HST motions only | 16 | 18.7 | 10 | 27 to 32 (p < 0.001) | 14 to 18 (p = 0.004 to 0.01) |

The ranges cover four laws for the ejection speeds (section 3). I chose 400 km/s after a first look. Limits at 350, 450 and 500 km/s are in `fast_counts.csv`: 350 is weaker (p = 0.004 to 0.05 for Gaia's centre), 450 and 500 are stronger for all laws that reach well above 500 km/s, partly because fewer stars are seen than the background alone predicts.
The counts and the background need no orbit model. The needed numbers do. [Evans et al. (2021)](https://arxiv.org/abs/2108.01100) predicted that Gaia would see about 125 stars from a black hole in the LMC, away from the Clouds, if it ejects one star in 10,000 years. That forecast covers another part of the sky and is not tested here.

**2. The slower stars point to the disc and to the SMC.** At 240 to 600 km/s and 5 to 30 degrees, 109 stars fly outward within 20 degrees, against 27 in the mirror field. Their mean parallax, -0.026 +/- 0.004 mas, is that of LMC stars (Gaia's zero point puts these at -0.03 to -0.04).

| Angle to straight outward [deg] | 0 to 5 | 5 to 10 | 10 to 15 | 15 to 20 | 20 to 25 | 25 to 30 | 30 to 35 | 35 to 40 |
|---|---|---|---|---|---|---|---|---|
| LMC field | 35 | 26 | 25 | 23 | 17 | 10 | 13 | 9 |
| Mirror field | 9 | 5 | 8 | 5 | 6 | 10 | 14 | 10 |
| Difference, mirror scaled by 0.73 | 28 | 22 | 19 | 19 | 13 | 3 | 3 | 2 |

The excess is broad and ends at 25 degrees. **The angles alone do not prove a disc.** The distances are unknown, and the LMC moves across the sky at about 440 km/s, so a star 10% nearer or farther than the LMC seems to move 45 km/s to the side. Even without measurement errors, stars that fly in straight lines from the centre show a median angle of 6 degrees, and such a source
fits these angles (p = 0.07 to 0.1). With gravity, which slows the stars, a centre alone is excluded (p < 0.0001). Largest share of the stars within 20 degrees that can come from the centre (95%), if the rest is not rarer towards zero angle:

| | Gaia | HST and velocities | HST only |
|---|---|---|---|
| Straight flight | 0.55 | 0.52 | 0.69 |
| With gravity | 0.29 | 0.25 | 0.40 |

**3. A model of the whole field.** Stars leave the disc, the centre or the SMC at a steady rate during the last 400 million years, move in the joint gravity of the Milky Way, LMC and SMC (the Milky Way moves too), and are observed with the real DR4 errors. Ejection speeds are relative to the rotating disc. The amplitudes are fitted to the counts in distance,
speed and direction.

- The LMC disc is needed: without it the fit is worse by about 150 in -2 ln L. A centre instead of the disc is worse by about 80 (mock data from the disc give 51 to 111, from the centre -58 to -12). The best exponential scale of the birthplace is 1.0 kpc; 0.5 and 0.3 kpc are worse by about 20 to 26 and 64.
- **About 36 of the outward stars in the second table are runaways of the SMC**, 59 of the LMC disc. Without the SMC the fit is worse by 17. A wider mask around the SMC (14 degrees) removes them and does not change the limits below.

Stars from the centre: found / 95% limit / needed for the survey stars (needed if only 2.5 to 4.2 solar masses are ejected).

| Ejection speed at the centre [km/s] | Gaia | HST and velocities | HST only |
|---|---|---|---|
| 500 to 1,200 | 0 / 7 / 39 (20) | 0 / 8 / 40 (20) | 3 / 22 / 38 (20) |
| 400 to 1,500, falling as v^-3 | 0 / 13 / 53 (29) | 0 / 21 / 54 (31) | 20 / 35 / 56 (31) |
| 437 to 537 (the speed found by Han et al.) | 0 / 10 / 73 (42) | 6 / 23 / 80 (47) | 16 / 30 / 80 (47) |
| 300 to 700 | 0 / 14 / 76 (44) | 8 / 29 / 72 (41) | 20 / 41 / 74 (44) |

**The weak case is the HST centre**, 1 degree from Gaia's. There the fit prefers 16 to 20 central stars for the slower laws, a gain of up to 3.8 in -2 ln L that none of 30 mock sets without a centre reached. With a disc scale of 1.0 kpc, which fits better, the gain falls to 1.8 (17% of mock sets). So this is a hint of about 2 sigma at best, for one of three centres. In that case a black
hole could have made half of the survey stars, or all of them if it ejects only the masses that the survey sees. Table 1 speaks against it: these central stars would have to be nearly all slower than 400 km/s.

With Gaia's centre the black hole can have made at most 2 of the 9.5 survey stars, or 2 to 4 if it ejects only 2.5 to 4.2 solar masses. Central stars added to mock data are recovered (12 and 35 come back as 8 to 11 and 31 to 34).

**4. The disc runaways reach the northern sky.** Carried forward in the same model, they give the HVS Survey 5.9 stars (68%: 4.4 to 7.1; 95%: 3 to 9) out of the 9 to 10 that trace back to the LMC. The chance that the disc alone gives 9 or more is 18%. So the disc can have made all of them if the survey was a little lucky. Part of the rest may be stars that do not belong to the LMC.

**5. No common meeting point was found, but the search is blunt.** If one cluster threw out the stars, several orbits should meet at one place and time. A search of the whole disc, with the rule fixed on mock data first, finds no significant point: the best one has p = 0.05 against 250 sets of mock runaways and p = 0.68 against 250 sets of the real stars with shuffled motions (a claim needed less than 0.01 in both).
It cannot exclude clusters: of 300 mock sets with a cluster, the first test alone finds one that threw out 20 of the 109 stars in a single burst in 80% of cases, 12 stars in 23% and 8 or fewer never, and the second test almost never confirms them. I therefore did not compare with known clusters.

## The arguments for the black hole, one by one

**The clump near Leo does not tell disc from centre.** Han et al. argued that the rotation of the disc would smear the clump. What sets its width is the ejection speed: they gave their disc stars 487 km/s.

| Source | Share of its survey stars in the 25 x 25 degree Leo box | ln L of the 21 sky positions above an even sky |
|---|---|---|
| Disc, speeds fitted near the LMC | 0.40 | 18.3 |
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

Nine of the ten fit both. Only HVS 10 rejects the centre. The sum is +4.5 (+3.5 to +16.2 over the models), reached by 0.04% of mock sets from the centre and usual for the disc. I do not use this as proof: two thirds of it is one star, and any error of the orbit model pushes the same way.

**"Runaways of the Milky Way would swamp the survey."** That holds at about 500 km/s. Most ejections found here have 200 to 300 km/s: enough to leave the LMC, which itself moves at 320 km/s, but not the Milky Way. Scaled by star formation (3 to 10 times the LMC), the 300 to 400 km/s class adds about 1 Milky Way star to the survey and the 400 to 500 class 2 to 7. The class above 500 would
add 15 to 45, more than exist, so its fitted strength is too high or the LMC is special.

**HE 0437-5439** (HVS 3) left the LMC at more than 800 km/s and is not part of this argument. [Its orbit misses the centre by at least 2 degrees](https://skydex.org/seven-hypervelocity-stars-not-from-sgr-a-star) in an earlier DR4 study.

## What throws the stars out of the disc?

About 19 stars of 2 to 12 solar masses per million years leave the LMC disc at 200 to 300 km/s and 2.5 (1.5 to 3.7) above 300: one per 150 and one per 1,100 supernovae of the LMC. Speeds up to 300 km/s are certain. Speeds above 300 improve the fit by 12 in -2 ln L, those above 400 by 8, those above 500 by 3; two stars with
measured velocities have 448 (433 to 460) and 431 (391 to 472) km/s. Measurement errors do not make them: 5.1% of the 200 to 300 km/s stars appear above 300, 4.7% without errors.

Of the 31 blue stars of the field with an SDSS-V velocity, 15 left the disc at more than 200 km/s and 8 at more than 300. In the mirror field it is 1 of 28 for both.

| Mechanism | Published limit | Verdict |
|---|---|---|
| Supernova in a close binary | [540 km/s for 3.5 solar masses, 320 km/s for 10, in extreme cases](https://arxiv.org/abs/1412.0657) | Can give 200 to 500 km/s; [under 1% of ejected companions pass 200 km/s](https://arxiv.org/abs/1807.05909). Plausible for the bulk, short for the fast ones, ruled out above 540 |
| Dynamical ejection in massive young clusters | [0.2 stars per cluster above 300 km/s, 0.02 above 450; 0.2 to 0.4 per million years in the whole Milky Way](https://arxiv.org/abs/1202.2356) | Too rare by a factor of 5 to 10 above 300 km/s, more if scaled to the smaller LMC |
| Encounter with a star above 100 solar masses in a cluster core | [300 to 400 km/s, in 1 to 4% of encounters](https://arxiv.org/abs/0903.0738) | Speed fits. R136 itself is too young (1 to 2 million years) for stars that left 10 to 100 million years ago; earlier clusters would be needed |
| Intermediate-mass black hole in a cluster | [typical 160 to 700 km/s, tail to 1,300](https://arxiv.org/abs/1808.07878) | Not ruled out. It would look like a disc source here, and its stars would point back to one cluster |

None is shown to work at the measured rate. This is the main open question of the disc explanation.

## How far the answer holds

| Changed | Range | Survey stars from the disc | Centre: limit / needed |
|---|---|---|---|
| Mass of the LMC | 1 to 2 x 10^11 solar masses | 5.6 to 6.6 | 6 / 35 |
| Mass of the Milky Way | 0.8 to 1.5 x 10^12 | 4.6 to 6.4 | 6 / 35 |
| Distance of the LMC, Sun's motion, LMC velocity | 49.1 to 50.1 kpc, three sets | 5.6 to 6.2 | 6 / 35 |
| Time since closest approach (follows from the above) | 46 to 62 million years | as above | as above |
| Scale of the disc | 1.0 to 2.2 kpc | 5.1 to 6.4 | 6 to 8 / 35 |
| Only G < 18.5 (too bright for old halo stars of the LMC) | | 5.5 | 4 / 24 |
| Mask around the SMC | 7, 10, 14 degrees | 5.9 to 7.0 | 6 / 29 to 35 |

All for Gaia's centre and ejection at 500 to 1,200 km/s; the other centres and speeds are in section 3.

## Limits

- Every number from the model carries simulation noise: a complete repeat changed -2 ln L by up to about 6 and star numbers by up to about 10%.
- All limits assume a **steady rate**. A black hole that ejected stars 100 to 300 million years ago and has been quiet since would have fed the survey and left nothing near the LMC today.
- The stars are selected by colour and motion. Few have spectra, so single stars in the list may be foreground. The mirror field corrects the numbers, not the names.
- Which survey stars belong to the LMC is taken from [an earlier DR4 study](https://skydex.org/hvs-survey-lmc-origin-dr4) (9 in all its models, HVS 10 in three of four). Distances are uncertain by 12%.
- The survey's selection is simplified (footprint, brightness, 2.5 to 4.2 solar masses, unbound by its own escape speed curve). The Milky Way model has no bar and no wake of the LMC.
- **Two errors in earlier versions**: one published LMC centre was paired with the motion of another, which made ejections above 300 km/s look common and let HVS 7 reject the centre. And the background was scaled over too wide a speed range: at 400 to 600 km/s the mirror field holds twice as many unrelated stars as the LMC field.

**What would settle it:** velocities and spectra of the 109 outward stars. They replace the unknown distances and speeds that blunt the tests above. A black hole gives stars whose orbits meet in one point; clusters give several points; supernovae give the whole disc.

## Files

`verify.py` downloads everything again and prints each number above (`direct`, `near`, `leo`, `single`, `velocity`, `range`, `meet`). `outward_stars.csv`: the 109 stars. `velocity_stars.csv`: those with measured velocity above 300 km/s. `fast_counts.csv`, `star_by_star.csv`, `range.csv`: the tables above in full. `survey_stars.csv`: velocities, masses and distances from
[Brown et al. (2014)](https://arxiv.org/abs/1401.7342) and Han et al. (2025). `lib/`: the orbit and population models.

Data: Gaia DR4 (ESA/Gaia/DPAC), SDSS-V DR20, dust map of Schlegel et al. (1998). [Boubert et al. (2017)](https://arxiv.org/abs/1704.01373) first proposed LMC runaways as hypervelocity stars, from a simulation.
