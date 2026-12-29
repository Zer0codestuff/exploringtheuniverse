# Halo stars have about as many brown dwarf companions as disc stars, despite a sixth of the iron

Giant planets are rare around stars poor in heavy elements. If heavy planets and brown dwarfs formed the same way, the old, metal-poor stars of the Milky Way's halo should almost lack them. We searched the raw Gaia DR4 epochs of 4514 halo stars and two disc samples of the same size for companions of 5 to 80 Jupiter masses, and used Gaia's raw images and spectra to weed out twin stars, which fake such companions.

As of 29 December 2026 we found no earlier rate for halo stars from DR4 (searched: Zenodo, Skydex, arXiv, Flywheel). Single halo candidates were listed before us on Skydex between 14 and 19 December; 20 of our 183 halo companions of any mass are in those lists. Fung reported on 21 December, for stars of the disc, that the metallicity of the hosts changes at 20 to 21.5 Jupiter masses ([Skydex](https://skydex.org/gaia-dr4-two-stage-substellar-formation-transition)). That claim concerns our lower box, where our data decide nothing.

**Correction of 29 December 2026.** The ratios between the samples, the exponents and the conclusions stand, but the rates themselves were 20 to 25% too low. Two errors caused this. We judged the false-alarm chance of injected companions by the noise of the star without the companion, although a real companion also raises its own noise estimate; so the search misses more than we said. And we divided by all stars, although a companion cannot be seen in the fifth of the stars that show another signal. Both affect the three samples almost equally: stars without another signal are 80.5% of the halo, 80.2% of the thick disc and 79.7% of the thin disc. The main ratio changes from 1.04 to 1.05.

![Rates and exponents](figure1.png)

*Left: share of stars with a dark companion on periods of 100 to 2500 days. The dashed line is how the rate of giant planets around Sun-like stars falls with metallicity. Right: the exponent that our halo and thin-disc rates allow.*

## Result

Rates are in percent of the stars without another signal, with 68% ranges, corrected with injected companions.

| | Halo | Thick disc | Thin disc |
|---|---|---|---|
| Stars | 4514 | 4640 | 4471 |
| Without another signal | 3635 | 3720 | 3562 |
| Median [Fe/H] | -0.91 | -0.28 | -0.10 |
| 5 to 25 Jupiter masses: found, of these dark | 19, 5.7 | 8, 7.7 | 21, 11.1 |
| Rate | 0.35 (0.21 to 0.53) | 0.52 (0.35 to 0.73) | 0.79 (0.56 to 1.07) |
| 25 to 80 Jupiter masses: found, of these dark | 66, 21.9 | 66, 34.2 | 58, 19.0 |
| Rate | 0.66 (0.50 to 0.83) | 1.02 (0.83 to 1.23) | 0.63 (0.47 to 0.81) |

Divided by every star of the sample, the rates are 0.28, 0.42 and 0.64% in the lower mass range and 0.54, 0.83 and 0.51% in the upper. These are lower limits, because a companion beside another one is missed.

- **Brown dwarfs of 25 to 80 Jupiter masses show no clear dependence on metals.** Halo over thick disc is 0.64 (0.33 to 1.20 at 95%), where a planet law of b = 1.2 would give 0.26. Halo over thin disc is 1.05 (0.50 to 2.20 at 95%). Written as rate ~ 10^(b [Fe/H]), b = -0.02 (-0.37 to 0.38). Giant planets of Sun-like stars follow b = 1.2 to 2 [1, 2]; less than one part in 10,000 of our posterior reaches 1.2. This holds with each of our four ways to treat twins, whose 95% ranges span -0.60 to 0.38.
- **At 5 to 25 Jupiter masses the question stays open.** Halo over thin disc is 0.44 (0.13 to 1.26), b = 0.46 (-0.11 to 1.52). Two halo companions out of three in this box are probably twins, so few real ones are left. A planet-like b = 1.2 is not excluded (6% of the posterior lies above it), nor is no trend at all.
- **We see no significant break between the two mass ranges.** The ratio of the two ratios is 0.42 (0.10 to 1.53), below 1 with 91% probability. The thick disc shows the same value (0.40), so nothing here is special to the halo.
- **Two in three are impostors.** 57 of the 85 halo companions of 5 to 80 Jupiter masses are pairs of similar stars, and 138 of 238 in all samples. A DR3 study found about 70% [3].

## What this says about formation

- **Excluded:** that most companions of 25 to 80 Jupiter masses at 0.3 to 3 au form like giant planets, by building a core from solids.
- **Allowed:** formation like a second star. The close-binary fraction rises towards low metallicity [4], which would give halo over thin disc 1.7. Our 25 to 80 Jupiter-mass ratio is compatible with that (10% of the posterior lies above) and with no trend.
- **Not decided:** where the change to planet-like formation happens. Two DR3 studies find star-like metallicities down to about 20 Jupiter masses [3], and a boundary at 2% of the host's mass [5], about 11 Jupiter masses for our typical host of 0.53 solar masses. Our lower box straddles both.

These stars are mostly dwarfs of 0.35 to 0.7 solar masses. We extend the metallicity range of [3], which reaches -0.5, to the halo.

## Stars born in another galaxy

We also compared 523 stars on Gaia-Enceladus orbits, or 936 including retrograde ones, with 1547 stars born in the Milky Way at the same metallicity. Groups were fixed before counting.

- **Stellar companions** of 80 to 400 Jupiter masses are as common in both: accreted over native 0.93 (0.43 to 1.77), Gaia-Enceladus alone 0.64 (0.17 to 1.51).
- **Brown dwarfs:** 0.97 (0.11 to 4.6), too few to tell.
- **Planets:** we expected 0.5 in the Gaia-Enceladus group and found none. A comparison needs about 30 times the sample.

## The best single case

Gaia DR4 1732989587058316800 (G 15.4, 71 pc) moves backwards around the Galaxy at 362 km/s relative to the local disc. Gaia lists it as candidate ASOI-02496, and Barber published it before us, on 14 December 2026, as LP 576-37 with 4.6 to 5.3 Jupiter masses, also without excluding a twin ([Skydex](https://skydex.org/gaia-dr4-extragalactic-lp-730-23), [Zenodo](https://doi.org/10.5281/zenodo.25225868)). Its wobble fits a companion of 7 Jupiter masses (68%: 5.9 to 13.6; 95%: 5 to 55) on an orbit of 5.4 years or longer. We can say that it is probably dark, not that it is a planet:

- the spectrum puts the star on the single sequence (0.0 mag, where a pair needs about -0.7);
- it is already 1.4 mag fainter than quiet stars of the same colour near its listed metallicity, and a pair would need two stars each fainter by another 0.75 mag. Only 2 of 73,000 nearby stars of its colour are that faint;
- the images cannot decide (second light 0.10 +- 0.10, where a pair would show 0.24). Together, and with twins twice as common as dark companions here, a twin keeps a probability of about 7%.

One infrared spectrum near periastron would settle it: two stars would show lines 10 to 25 km/s apart, while a planet moves its star by about 0.3 km/s.

## Method

1. **Samples.** Parallax above 4 mas, G below 16. Halo stars move faster than 200 km/s against the local disc, or faster than 150 on retrograde or very eccentric orbits. For each we drew one thick-disc and one thin-disc star of the same brightness and distance. No cut uses colour or image quality, because such cuts remove twins from one sample more than from another. Stars without parallax in Gaia's main table, nearly all binaries, are included (3.5 to 4.5% of each sample).
2. **Search.** Periodogram on the raw along-scan epochs, then a Kepler fit. A detection needs S (half the log chi2 ratio) above 22, above 15 with a free acceleration, and a false-alarm probability below 1e-3 when residuals are sign-flipped by visit. The same code searched 12,564 companions injected into 6282 randomly chosen stars without a signal of their own, with the sign-flip test done on the epochs that contain the companion. This gives completeness of 0.40 to 0.46 in the lower box and 0.84 to 0.91 in the upper.
3. **Twins in the images.** A pair of similar stars stretches Gaia's image along the line that joins them. We compare that width with 322 quiet stars on the same track. This decides only the nearer systems: of 85 halo companions, 7 are seen as pairs and 7 as single.
4. **Twins in the spectra.** The shape of the Gaia XP spectrum predicts the absolute brightness of a single star to 0.23 mag. A pair is up to 0.75 mag brighter. The prediction is trained on all three samples together and does not know which sample a star belongs to.
5. **Counting.** Each companion enters as a probability of being dark, not as a cut. In every sample and mass range the numbers of dark companions and twins are both free.

## What could still be wrong

- **No test on known objects.** None of our stars has a published velocity companion in this mass range, so the completeness rests on injections alone. For brighter Sun-like stars the same search found 10 of 31 known giant planets where injections predict 14.3 +- 2.4 ([node](../gaia-brown-dwarf-planets-are-twins/content.md)). An error of that kind would raise all rates together and leave the ratios.
- **Our own first answer was wrong.** With brightness for given colour and metallicity as the twin test, the lower box looked empty in the halo (ratio 0.30, break significant at 98.8%). Metallicity errors shift that test, and the spectra did not confirm it. By a rule fixed beforehand the claim was dropped.
- **Uneven pairs.** A second star with a tenth of the light is hardly brighter and can pass as a brown dwarf. This hits all samples and pulls the ratios towards 1.
- **Metallicities** come from Gaia spectra or XP colours, with errors of 0.1 to 0.3 dex; 7 to 12% of the stars have none and count in the rates only.
- **The planet law** was measured on heavier, Sun-like stars and lighter planets. For M dwarfs it may be steeper.
- **Mass.** All masses assume a dark companion. The refits agree within their errors except where noted in the output.

## Reproduce

`python verify.py` repeats the image test, trains the spectrum test, and recomputes all rates and exponents from `data/`, then refits the 48 companions of 5 to 25 Jupiter masses with separate code. `--raw` downloads the raw images of two stars and measures them again.

[1] Johnson et al. 2010, arXiv:1005.3084. [2] Fischer & Valenti 2005, ApJ 622, 1102. [3] "Brown dwarfs and stars are dynamically indistinguishable as companions in AU-separation binaries", 2026, arXiv:2611.21800. [4] Moe et al. 2019, arXiv:1808.02116. [5] "The Brown Dwarf Desert is a Mass-Ratio Desert", 2026, arXiv:2611.12881. Individual halo candidates have been listed before in Flywheel node 36ae61bd.
