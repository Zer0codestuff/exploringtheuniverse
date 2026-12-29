# Gaia's planet hosts among brown dwarfs are mostly too bright to be single

Gaia sees a planet as a wobble in its host's light. Two brown dwarfs of nearly equal mass and brightness also wobble only slightly, because their common light centre barely moves. Such a twin pair looks exactly like a small dark companion, but it is about twice as bright as a single dwarf.

Gaia's DR4 planet catalogue lists 93 candidates around hosts below 0.1 solar masses [1]. For 13 of them the catalogue mass is that of a brown dwarf (the paper counts 14). For 12 of those 13 it assumes a fixed host mass of 0.05 solar masses and gives a planet probability of at most 0.5. Its authors show that one, GJ 1001 BC (here LHS 102 BC), is a known twin, and say that the inner orbit of the known pair 2MASS J0700+3157 may be spurious. We applied the brightness test to all of them, searched the raw epochs of every ultracool dwarf (M7 and later) within 40 pc ourselves, and then looked for the second star directly in Gaia's raw images.

As of 29 December 2026 we found no earlier brightness test of these hosts and no earlier claim about 2MASS J2314+6939 (searched: Zenodo, Skydex, arXiv, Flywheel). LP 655-48 b, one of the hosts that pass our tests, was shown to be a dark companion before us by Kronander on 16 December 2026, with Gaia image statistics, Keck images and spectra ([Skydex](https://skydex.org/lp-655-48-gaia-dr4-cold-giant)).

**Correction of 29 December 2026.** The brightness test, the images and the list of signals are unchanged. The rates were wrong, for two reasons. First, we measured what the search misses with injected companions, but judged their false-alarm chance by the noise of the star without the companion; a real companion also raises its own noise estimate, so the search misses more than we said. Second, we divided by all stars, although a companion cannot be seen where another signal is stronger (7 to 8% of the ultracool dwarfs, 20 to 23% of the stars above 0.66 solar masses). With both repaired, all rates and limits rise: the ultracool rate from 0.28% to 0.33%, its limit from 1.12% to 1.34%, the rate for 0.66 to 0.85 solar masses from 1.37% to 1.86%, and for 0.85 to 1.12 from 1.92% to 2.81%. The growth of the rate with host mass gets steeper and more significant (exponent 1.1 instead of 0.9). The headline stands.

![Brightness test](figure1.png)

*Left: signals from our own search with periods of 100 to 1400 days. Heavier hosts, searched with the same code, are the control. Right: Gaia's candidate hosts against all ultracool dwarfs. The last bar collects 2.4 and above.*

## Result

- **Gaia's candidates.** 11 of the 13 brown dwarf hosts are more than 0.45 mag brighter than single dwarfs of the same colour, against 12% of all ultracool dwarfs (chance 5e-9). For three the images show the second star: LHS 102 BC, 2MASS J0835+0548 and 2MASS J2036+1051. Nine lie in the range of a near-equal pair (0.48 to 0.91); two (1.69 and 1.86) are probably young stars. The two at 0.53 and 0.57 are the least certain of the nine. Below 0.1 solar masses, 60 of the 85 hosts with usable photometry are too bright.
- **Our search.** 1603 dwarfs gave 29 signals between 0.2 and 40 Jupiter masses. Between 1 and 13.3 Jupiter masses, **six of seven** hosts are too bright (chance 4e-5); the seventh, 2MASS J2314+6939, is bright for its spectral type but not for its colour. Overall it is 24 of 29, or 25 with J2314.
- **The twins are visible.** Eight of the 29 hosts show a second star in the raw images, four of them among the seven planet-like signals. Three show none: LP 655-48, Gaia DR4 4206320171755704320 and J2314+6939. The other 18 are too close or too faint for the test.
- **Control.** Of 26 signals around stars of 0.65 to 1.1 solar masses, one host is too bright. Eleven are published velocity planets, recovered blind near their known periods.
- **A pair population fits the masses.** We put near-equal pairs with mass ratios distributed as q^x through the survey, scaled to the observed total. The scale is therefore fitted (about 4% of dwarfs in such pairs); only the split between 1 to 13.3 and 13.3 to 40 Jupiter masses is tested. Observed: 6 against 18, or 7 with J2314+6939, which the images now speak against.

| Exponent x | 0 | 2 | 3 | 4 | 6.1 | 10 | 15 |
|---|---|---|---|---|---|---|---|
| Expected split of 25 | 2.4 / 22.6 | 4.8 / 20.2 | 5.8 / 19.1 | 6.7 / 18.3 | 8.0 / 16.9 | 10.1 / 14.8 | 12.6 / 12.3 |
| p, 7 against 18 | 0.02 | 0.38 | 0.73 | 1.00 | 0.84 | 0.28 | 0.04 |

Published exponents for ultracool pairs run from about 3 to above 10 [2, 3], and that range fits. The test excludes only extreme exponents, so it shows consistency, not proof.

The seven planet-like signals:

| Host | Distance (pc) | Period (d) | Mass if dark (Jupiter) | Too bright by (mag) | Raw images |
|---|---|---|---|---|---|
| LHS 102 BC | 12.3 | 716 | 3.2 | 0.70 for its spectral type | pair (also resolved by Hubble) |
| Gaia DR4 4692269642240299648 | 34.5 | 1131 | 4.7 | 0.94 | pair |
| Gaia DR4 1131192994474861312 | 38.4 | 684 | 7.4 | 0.78 | pair |
| Gaia DR4 183740006593245568 | 29.6 | 544 | 10.7 | 0.83 | undecided, leans single |
| 2MASS J0835+0548 | 39.9 | 1147 | 12.3 | 0.88 | pair |
| 2MASS J2314+6939 | 22.1 | 1058 | 12.4 | 1.07 for its spectral type, 0.03 for its colour | single |
| 2MASS J0016-4056 | 35.3 | 1312 | 13.2 | 0.72 | undecided, leans pair |

Four signals pass the brightness test as single dwarfs with dark companions: LP 655-48 b (0.63 +- 0.10 Jupiter masses, a Gaia candidate around a 0.1 solar-mass star), Gaia DR4 4206320171755704320 (19.8 +- 0.4, 611 days, 19.7 pc), WISEA J0659+1717 (28 +- 3) and Gaia DR4 1867314345651278848 (36 +- 4). The images confirm the first two and cannot decide the others.

![Second light in the raw images](figure3.png)

*Our signals with usable errors, sorted by companion mass if dark (in brackets, Jupiter masses). A dark companion gives zero; the black mark is what a pair of similar stars on the same orbit would show.*

## How often do brown dwarfs have giant planets?

All rates here are per star without another signal. With too-bright hosts removed and J2314+6939 kept, 1284 ultracool dwarfs remain, 1186 of them without another signal. One companion of 1 to 13 Jupiter masses at 100 to 1400 days is left among them, J2314+6939 b: a rate of 0.33% (0.12 to 0.73), and at 95% confidence **fewer than 1.34% have such a companion, and fewer than 0.82% one of 3 to 13 Jupiter masses.** If J2314+6939 were a pair after all, the limits would be 0.85% and 0.52%. Injected planets give the completeness:

| Host mass (Sun) | Found, 1 to 13 Jupiter masses | Completeness | Rate |
|---|---|---|---|
| below 0.075 | 1 of 384 | 0.16 | 1.9% (0.7 to 4.1) |
| 0.075 to 0.13 | 0 of 802 | 0.36 | below 1.04% |
| All ultracool | 1 of 1186 | 0.30 | 0.33% (0.12 to 0.73) |
| 0.13 to 0.2 | 3 of 551 | 1.00 | 0.58% (0.31 to 0.96) |
| 0.2 to 0.35 | 4 of 823 | 1.00 | 0.51% (0.30 to 0.80) |
| 0.35 to 0.66 | 4 of 702 | 0.92 | 0.64% (0.38 to 1.01) |
| 0.66 to 0.85 | 13 of 1103 | 0.64 | 1.86% (1.40 to 2.42) |
| 0.85 to 1.12 | 11 of 862 | 0.46 | 2.81% (2.06 to 3.73) |

Limits are at 95%. Divided by every star of the sample, the rates from top to bottom of the last six rows are 0.31, 0.52, 0.45, 0.56, 1.50 and 2.19%; these are lower limits, because a planet beside another companion is missed.

**Check on known planets.** 31 stars of 0.66 to 1.12 solar masses in the sample have a published velocity planet of 1 to 13 Jupiter masses in this period range. We found 10; injections predict 14.3 +- 2.4. For each planet we used the smallest mass that the velocities allow and a random tilt; with comparison stars as noisy as the host the prediction is 13.2 +- 2.3. The search therefore finds slightly fewer planets than predicted (1.4 to 1.8 sigma). If that is real, the rates above 0.66 solar masses are too low by up to a factor of 1.4, which would make the growth with host mass steeper. Velocity hosts often have further planets, which our injections do not include. A first version of this check used the masses that catalogues give as true and expected 18.8 +- 2.2 of 34 with 11 found; we rejected it because several of those masses contradict the raw data. HD 10180 g and HD 7199 b, listed with 10.6 and 11.5 Jupiter masses, have 0.07 and 0.29 from velocities and leave no clear signal. No ultracool dwarf of the sample has a planet known from another method; the published companion of 28 Jupiter masses of DE0823-49 is recovered.

A previous astrometric survey of 20 dwarfs gave below 9% for more than 5 Jupiter masses at 0.01 to 0.8 au [4].

![Rate against host mass](figure2.png)

*One search code from brown dwarfs to Suns. Labels count companions, arrows are 95% limits, bands are 95% ranges of a power law.*

The rate grows with host mass. For 1 to 13 Jupiter masses the exponent is 1.1 (0.6 to 1.7 at 95%), for 3 to 13 it is 1.4 (0.7 to 2.4); without J2314+6939 they are 1.3 and 2.0. If every star counts, the first is 1.0 (0.5 to 1.6). If ultracool dwarfs had the rate of stars above 0.66 solar masses, finding so few would have a probability of 0.009 (0.001 without J2314+6939). They are compatible with the M dwarf rate (0.45). For brown dwarfs alone, one object in a small effective sample says little.

## 2MASS J2314+6939: most likely one brown dwarf with a dark companion

The signal is a 1058 +- 28 day orbit of a dwarf 22 pc away. The dark companion has 12.4 +- 2.2 Jupiter masses for a host of 0.063 solar masses, near the limit for burning deuterium.

- **The images show one star.** An equal pair on this orbit would be about 45 mas apart and stretch the image by a second light f(1-f) of 0.19 to 0.22. We measure 0.037 +- 0.040. A coeval pair that also explains the size of the wobble is rejected at 2.9 to 3.8 sigma, depending on how the image width is calibrated. An uneven blend (23% of the light in the second dwarf) is only 2.4 sigma away, but would need two dwarfs of different age.
- **The colours agree.** At nine wavelengths from 0.6 to 4.6 microns its absolute magnitudes match the median L5 dwarf within 0.3 mag, and within 0.06 mag in z, y, J, H and W1.
- **The published type does not.** As an L8 it would be 0.95 to 1.6 mag brighter than median L7.5 to L8.5 dwarfs in every band, more than two equal L8 dwarfs can give (0.75). So a single L5 needs that type to be wrong by three subtypes. Sums of two real dwarfs near L6 to L7 and L8 to T0 fit the photometry slightly better than one (chi2 5.7 against 11.3), as they do for a third of single L dwarfs.

This is not yet proof. We found no high-resolution imaging and no public copy of its spectrum; aperture masking on a 10 m telescope or one new infrared spectrum would settle it. With a mass ratio near 0.19 the companion may have formed like a second star rather than like a planet.

## Method

1. **Sample.** Nearby star catalogue within 40 pc, absolute G fainter than 14.2 and red, or literature type M7 or later. Counts per volume are flat to 40 pc down to about L3 and fall for later types. The ultracool dwarfs and the 0.66 to 1.12 solar-mass stars come from pre-DR4 catalogues, and no cut uses DR4's RUWE or matched transits, which are empty for stars DR4 has solved as binaries. Such stars are still slightly under-represented between 0.66 and 1.12 solar masses: 77% were searched against 95% of the others at absolute magnitude 5 to 6. No Gaia planet candidate inside the colour and brightness limits was missed there.
2. **Search.** Exact motion model, telescope offsets calibrated on other ultracool dwarfs, periodogram, then a Kepler fit. A detection needs S above 22, S above 15 with a free acceleration, and a false-alarm probability below 1e-3 when residuals are sign-flipped by visit. Expected false alarms: 0.2 at any period and mass.
3. **Brightness.** Absolute H magnitude against the 25 single dwarfs with the nearest G-J, J-Ks and W1-W2 colours, or J, H and Ks against the same spectral type. Limit 0.45 mag, 0.4 for late L and T. A second test with other colours (Ks against G-Ks, H against J-W2) and other code finds 24 of the 29 signal hosts and 9 of Gaia's 13 above 0.4 mag. Ours flags 15 of 15 resolved pairs of similar brightness and 0 of 14 with faint secondaries.
4. **Raw images.** Gaia sends down a small image window for each of up to nine CCDs per passage. We measure its along-scan width against the line-spread function of 105 quiet ultracool dwarfs, and fit the extra variance f(1-f) D^2 that a pair would add, where f is the light share of the second star and D the separation along the scan, known from the orbit. The same fit on 60 reference stars of similar brightness gives the error, and an equal star injected into the same windows gives the expected value. A verdict needs a likelihood ratio above e^3 for every light law from mass^4 to mass^10. For Gaia's 93 candidate hosts below 0.1 solar masses, on Gaia's periods: 6 pairs, 21 single, 66 undecided. All six pairs are among the too-bright hosts; 13 of the 21 single ones are among the 25 of normal brightness.
5. **Rates.** The same cuts apply to stars, signals and 16,544 injected companions around ultracool dwarfs and heavier stars, including the sign-flip test on the epochs with the injected companion inside. Companions were injected only into stars without a signal of their own (false-alarm probability above 1%), and only such stars and the hosts count. M dwarfs use our earlier 25 pc sample, whose hidden pairs are removed by image scatter and by the raw images (GJ 773 B) instead. Heavier stars: 3022 within 40 pc.

## What could still be wrong

- **Youth** also makes a dwarf bright. DE0823-49 is flagged, yet it is a known young system with a real 28 Jupiter-mass companion [5]. Four other flagged hosts, all with companions above 20 Jupiter masses, have reported or suspected signs of youth. "Too bright" therefore means not established as a planet host. Gaia candidates more than 1.1 mag too bright are probably young stars.
- **J2314+6939** carries the whole ultracool rate. It is single at about 3 sigma, not by a resolved image.
- **183740006593245568** is counted as a pair for its brightness, but its image leans single (likelihood ratio 9 to 1). If it is a planet host too, the ultracool limit rises to 1.8%.
- **Most pairs are not seen.** Eight are; one infrared spectrum near quadrature would show others: a near-equal pair at two years splits by roughly 10 km/s, while a 13 Jupiter-mass planet moves its host by 1.5.
- **J0700+3157** (Gaia DR4 890663968224294400), a known wide pair and a Gaia candidate, shows no equal partner on Gaia's 1370-day orbit. We did not detect that orbit ourselves.
- **Brown dwarfs alone** are weakly constrained, since most are faint. The limit rests mainly on dwarfs near the hydrogen limit.
- **Mass function.** The rates assume dN/dlnM ~ M^-0.3. With M^-1 the 1.34% limit becomes 1.81%, and the 0.82% limit stays.
- **M dwarfs.** GJ 12531, 0.56 mag too bright for its colour, is single in the images. A later search of 97 M dwarfs without a catalogue parallax, not included here, leaves the M dwarf rates unchanged within their errors.

## Reproduce

`python verify.py` recomputes the brightness test, the pair model, the image test and all rates from `data/`, then refits the 29 orbits with separate code. `--raw` compares the epochs of one host with the Gaia archive and measures the raw images of two hosts again, J2314+6939 among them. `python j2314.py` repeats the photometric test of 2MASS J2314+6939.

[1] Gaia Collaboration 2026, arXiv:2612.15775. [2] Fontanive et al. 2018, arXiv:1806.08737. [3] Laithwaite & Warren 2020, arXiv:2006.11092, who used overluminosity to count ultracool pairs. [4] Sahlmann et al. 2026, arXiv:2610.09965. [5] Sahlmann et al. 2015, arXiv:1505.07972.
