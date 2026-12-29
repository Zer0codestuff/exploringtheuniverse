# Which of Gaia's small orbits are real?

![Left: measured over predicted velocity swing against published period. Right: companion masses of the gold sample with the suspect one-year orbits marked.](figure1.png)

*Left: 1 means that the stars move as their published orbits predict, 0 means no such motion. Bars are 95% ranges. Right: masses in the gold sample of Gaia Collaboration, Segransan et al. (arXiv:2612.06171).*

## Question

Gaia finds companions from the small wobble of a star on the sky. Many December 2026 papers use these orbits to study brown dwarfs, above all the "desert": the lack of companions of about 15 to 35 Jupiter masses (M_J). Are the orbits right?

Gaia also measured the velocity of the brighter stars at every visit. For the solution types tested here the velocities did not enter the orbit. If the orbit is right, it predicts the velocity curve except for its sign.

**Two independent studies published after ours (23 December 2026) agree.** Li tested 6,585 orbits with Gaia velocities on 24 December [on Skydex](https://skydex.org/gaia-dr4-substellar-orbits-velocity-test): of the pile-up at 1600 to 1900 days about half is false, below 100 days most are. A follow-up of 27 December covers 314,149 orbits of all masses. Baacke used a different test on 29 December [on Zenodo](https://doi.org/10.5281/zenodo.25754779), the motion of the stars since Hipparcos (1991): 52% of 855 periods of 1500 to 2200 days are rejected, against 5% in a control group. As of 29 December 2026 we found no earlier test of these orbits as a class (searched: Zenodo, Skydex, arXiv, Flywheel).

## Test

For each star we predict the velocity curve from the published orbit and measure one number, the ratio of the measured to the predicted swing. We use 45,911 stars with DR4 epoch velocities. Classes (solution type, period, significance = size of the orbit over its error), cuts, pass criteria and a forecast were written down before the velocities were opened. The 104 stars of an earlier look were left out of the frozen test.

**One orbit per star.** About 68,000 stars have two published orbits, mostly from the standard pipeline (`Orbital`) and from an alternative one (`OrbitalAlternative`). We use the alternative orbit then, as the gold sample does. In our first run the choice between the two was random; we fixed this after the look and ran everything again. All numbers here are from the second run. No ratio in the table below changed by more than 0.05.

**Null.** Random shifts of the orbital phase, 200 per class.

**Controls.** Two of the four frozen controls missed their target (1 within 0.1). We found the reasons and repaired the comparison after the look:

- Orbits that include velocities (AstroSpectroSB1) gave 1.47, because light of the companion shrinks the wobble. Compared with their published velocity swing they give 0.98 (0.98 to 0.99).
- Companions known from velocities gave 0.78, because some Gaia orbits belong to another period. With matching periods the result is 0.82 +- 0.03. The literature velocities of the same stars give 0.86: Gaia's orbit itself predicts too much for weak or very eccentric orbits, and the test sees it.
- Strong orbits (significance above 40, below 1000 days) gave 1.07 at 80 to 150 M_J and 1.10 at 13 to 80 M_J (1.03 and 1.27 in the first run). Values above 1 mean that the companion shines and is heavier than "dark" implies.

**Expected value.** Noise makes weak orbits too large. We put 15,000 companions of known mass and periods up to 50,000 days into the raw epochs of quiet stars, plus 6000 near one year, and fitted them blindly. All shares below include this bias.

## Results, 13 to 80 M_J

| Class | Stars | Ratio | Expected if right | Share right (95%) |
|---|---|---|---|---|
| Orbital, 1500 to 2000 d, significance < 40 | 5506 | 0.34 | 0.87 | 33% (31 to 36) |
| Orbital, 400 to 1500 d, significance < 10 | 2118 | 0.77 | 0.88 | 94% (90 to 98) |
| Orbital, < 100 d, significance < 10 | 266 | 0.26 | 0.81 | 30% (23 to 38) |
| Alternative, not strict, < 100 d, significance < 10 | 263 | 0.07 | 0.54 | 7% (3 to 14) |
| Gold, 330 to 400 d, significance < 10 | 35 | 0.25 | 0.59 | 50% (23 to 80) |
| Gold, all other | 519 | 0.99 | 0.94 | 100% (98 to 100) |

The shares assume that wrong orbits show no motion. They are upper limits where wrong orbits are pieces of longer ones (see Limits).

By the frozen rule 40 of 53 classes are sound, 6 are unsafe and 7 stay open (`data/classes.csv`).

**Long orbits are pieces of longer ones.** The forecast from the injections was a ratio of 0.2 to 0.55 at 1500 to 2000 days for significance below 20. We measure 0.32 to 0.35. Gaia observed for 5.5 years; an arc of a longer orbit is then fitted as a full orbit near the length of the data. Among the stars without the predicted motion, 42% of 726 drift slowly in velocity (p < 0.01). In the injections the true periods are typically 6000 to 10,000 days.

**Short and one-year failures have no companion that we can see.** Of 595 failed orbits below 100 days 1.0% drift, of 63 near one year none; chance gives 1%.

**How many.** The 1500 to 2000 day class with significance below 40 holds 25,081 stars (Orbital and OrbitalPoorlyConstrained), 24% of the 102,465. Over all orbits of 13 to 80 M_J our model expects 64% to move as predicted.

**In the gold sample the second pipeline is the warning sign.** Of the 38 weak one-year gold orbits of 13 to 80 M_J, 27 have no standard orbit, only the alternative one. Their stars do not move: ratio 0.04 (0 to 0.15, 25 stars). The 11 with both orbits give 1.07 (0.86 to 1.28, 10 stars). We chose this split after the look. Away from one year, gold stars with only the alternative orbit are fine (1.01).

## What changes for the brown dwarf desert

- **2612.06171 (gold sample).** Sound, except for 50 weak orbits of 330 to 400 days. They hold 15 of the 115 companions at 15 to 35 M_J, and 24% of those at 25 to 30 M_J. The best estimate is that about 11 of the 15 are false (95% range 2 to 15). Without all 15, the density at the minimum falls by 12% and the minimum moves from 20.3 to 21.7 M_J, within its error. The desert is real and slightly emptier. The authors warn that they have no measured false-positive rate; this is one.
- **2612.20585.** Requires a minimum signal, which removes about two thirds of the 50. It describes the band at 340 to 400 days as low signal. Little changes.
- **2612.37650.** Drops 330 to 400 days in one of its checks. We advise it for the main sample too.
- **Outside the gold sample** counts of brown dwarfs should not use orbits of 1500 to 2000 days unless the star also has an alternative solution in the archive's strict sample, or the significance is above 40. Strict alternative solutions there give 0.97 (significance below 40), standard ones without an alternative 0.34.

## Table

`data/orbits.csv.gz` lists 106,790 stars: ratio with error, verdict for each star with enough signal, and the probability to move as predicted. Stars without velocities get the probability from similar orbits (period, significance, eccentricity, type, mass, period error). In folds never used for training, groups with an expected ratio of 0.28, 0.59, 0.93 and 1.15 gave 0.25, 0.60, 0.91 and 1.13. `lambda_error` already includes the scatter of each star; `error_scale` is the factor by which its variance was raised.

## Limits

- **The share for 1500 to 2000 days is an upper limit.** Pieces of longer orbits move a little. If we let wrong orbits do so, 33% becomes 29% (26 to 32) and the fit improves by 31 in ln L. Without any assumption on the shape, 23% (20 to 27) of the stars show at least 0.6 of the predicted swing. The shares of the other classes in the table change by at most 2 points.
- The one-year window was found after the look, by asking why the gold sample gave 0.7 at 13 to 40 M_J. It is one of about 17 period bins; the same dip appears outside the gold sample in the alternative solutions (strict 0.36, not strict 0.04) and is weaker in the standard ones (0.82).
- The ratio 0.25 for weak one-year gold orbits leans on one bright star, Gaia 6093644142951457024 (ratio 1.3, both orbits exist). Without it the ratio is 0.12 and the share right 45% (19 to 76).
- For the gold desert alone the test has 14 usable stars at 15 to 35 M_J, so the real share there is poorly known: 23% (1 to 84).
- A ratio near 1 proves the orbit, not that the companion is dark. A pair of similar stars moves in the same way.
- Shares for stars without velocities assume that fainter stars with the same orbit parameters behave alike.
- Below 13 M_J the probabilities rest on weak velocity signals; use the class results, not single stars.
- "Share right" depends on the injected population (flat in log period and log mass, eccentricity 0 to 0.95).
- "No such motion" means not with this mass and orbit. A lighter companion can remain.

## Reproduce

`verify.py` downloads the orbits, the gold sample flag and the epoch velocities again and repeats the test on the gold sample and up to 900 stars in each of three classes. A run on empty storage took under 5 minutes and passed. The shares, the per-orbit probabilities and the injections are shipped as data, not recomputed.
