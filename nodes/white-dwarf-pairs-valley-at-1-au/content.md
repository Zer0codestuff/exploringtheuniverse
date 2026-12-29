# Pairs of white dwarfs are three times rarer at 1 to 3 AU than closer in, but the valley is not where models put it, and not empty

Two Sun-like stars that orbit each other end as two white dwarfs. On the way, each swells into a giant. If the partner is inside the reach of the giant, mass flows and the orbit changes, often drastically. What exactly happens then is one of the weakest points of binary evolution. It decides how many pairs become gravitational wave sources for LISA and how many merge and perhaps explode.

Models say that this step clears a gap in the separations near 1 AU. [Korol et al. 2022](https://arxiv.org/abs/2203.03659) saw one edge of it in Gaia EDR3, but **only from how badly single stars fit, without a single orbit**. Gaia DR4 publishes the measurements of every epoch, so the orbits can now be counted. I searched 8,273 white dwarfs blindly and measured how many orbits the search misses.

**Result 1. The valley is real.** Per factor of 10 in separation, 0.52% (0.41 to 0.66) of the white dwarfs have a white dwarf partner at 0.85 to 2.8 AU. At 0.1 to 0.6 AU it is 1.60%, three times more. I predicted the valley from one half of the sample and it came back in the other.

**Result 2. It starts further out than in the models, and it is not empty.** The standard models of Korol et al. run out of pairs between 0.2 and 0.6 AU. The real edge is near 0.8 AU.

**Result 3. The orbits are nearly circular up to 2.8 AU.** Of 25 well-measured pairs at 0.6 to 2.8 AU, 22 have an eccentricity below 0.1, against 2 of 54 ordinary double stars. My sharper prediction, that at least 75% are circular, **failed** its blind test (see below).

**Result 4. Neither textbook recipe makes most of these pairs.** The star that died last has about 0.5 solar masses at every separation. That is too heavy for a calm, stable transfer from a red giant, and many orbits are too wide for an ordinary common envelope.

![Density of pairs against separation, with two published models.](figure1.png)

## How the count works

- **Stars:** 8,273 white dwarfs with enough Gaia epochs: G < 17.5 within 100 pc, G < 17.5 within 150 pc and G < 16 within 200 pc.
- **Search:** periods from 0.02 to 8 years, any eccentricity. I counted only orbits that move the light centre by a clear amount, and dropped stars with extra infrared light (red dwarf partners).
- **What is missed:** 44,942 made-up pairs, added to real stars, went through the same search. The fit uses the light profile of two images, because pairs beyond about 3 AU begin to look double.
- **Does the search invent a valley?** No. 1,865 ordinary dwarfs in the same search show more partners at 1 to 3 AU than close in, not fewer (grey line). In addition, 15 of 16 [known pairs](https://arxiv.org/abs/2612.36286) with Gaia periods came back blindly with the right period; the 16th has 5 days, below my range.

- **Single stars published before.** The new result is the count, not the single pairs. Among the 99 pairs with masses, at least four had been reported as binaries with DR4 before 23 December 2026: 1202123726533582848 ([green-notes](https://skydex.org/orthogon-w12a-gaia-dr4-highgof-wd-dark-companions), 14 December), 6327970313008070784 and 2931128885321830400 ([Andrews](https://doi.org/10.5281/zenodo.25070507), 10 December), and 3324963367588643968 ([Skydex](https://skydex.org/2mass-j06205440-zz-ceti-binary-white-dwarf), 12 December). [Flanagan](https://doi.org/10.5281/zenodo.25001233) (9 December) listed five candidate pairs beyond 2 AU, outside the gap that models predict. We found no earlier count of the valley with DR4 orbits on arXiv, Zenodo or Skydex (29 December 2026).

| Separation [AU] | Pairs | Partners per factor 10 |
|---|---|---|
| 0.1 to 0.6 | 57 | 1.60% (1.41 to 1.83) |
| 0.6 to 0.85 | 10 | 1.11% (0.81 to 1.52) |
| **0.85 to 2.8** | **17** | **0.52% (0.41 to 0.66)** |
| 2.8 to 7 | 22 | 0.85% (0.69 to 1.05) |
| 240 to 1,500 (seen as two stars) | 85 | 1.25% (1.11 to 1.39) |

The chance that there is no valley is below 1 in 100,000 against the inner side and 1 in 10,000 against the resolved pairs. Against 2.8 to 7 AU alone it is 6%, so **the outer edge is not pinned down**.

## The blind test, with its failure

I fixed three tests in writing on 3,407 stars and then opened the other 4,866 once.

| Prediction | Held-out result | Verdict |
|---|---|---|
| Fewer pairs at 0.8 to 2.8 AU than on both sides | 0.55% against 2.17% inside and 1.33% outside; p < 1e-5 and p = 0.0016 | **confirmed** |
| Pairs that never touched (eccentricity above 0.15) are missing at 0.6 to 2.8 AU | 5 found, 30 expected if the resolved pairs continued inwards; p = 2e-6 | **confirmed** |
| At least 75% of the pairs there have an eccentricity below 0.1 | 10 of 17; lower limit 36%, needed 50% | **not confirmed** |

The failure has two parts. One of the seven eccentric orbits is a false one (two slowly moving images fit better), and several others are too weak to measure an eccentricity. But at least two are truly eccentric: Gaia DR4 6063834291071951232 (0.46 at 2.7 AU) and 6759264911626162560 (0.33 at 1.2 AU). The DR4 catalogue gives the same values.

**A correction I had to make afterwards.** The weakest orbits inside 0.6 AU are mostly noise: 20 found where the made-up pairs predict 5, and 17 of the 20 are not in the DR4 catalogue. The numbers in this text therefore use a stricter limit than the frozen rule. This lowers the inner side from 2.1 to 1.6% and works against the valley. All 84 pairs below 2.8 AU that DR4 also lists have the same period there.

![Eccentricity against separation for well-measured orbits.](figure2.png)

Eccentricities are shown only for strong signals, because weak ones lie: of made-up circles with a weak signal, 45% come out above 0.3; with a strong one 0.4%. Beyond 2.8 AU the orbits are mixed, 5 of 12 below 0.1.

## Against the models

| | Where pairs run out | Gap |
|---|---|---|
| Korol et al. 2022, two common envelopes ("alpha-alpha") | about 0.2 AU | 0.2 to 3 AU in the widest variant, 0.8 to 2 AU in the narrowest |
| the same, first one by angular momentum ("gamma-alpha") | 2% at 0.2 AU, 0.2% at 0.56 AU | same |
| [Roy and Kalita 2026](https://arxiv.org/abs/2602.00724) (COMPAS) | about 0.46 AU | 0.46 to 2.3 AU |
| **this count** | **1.8% at 0.35 to 0.6 AU, 1.1% at 0.6 to 0.85** | **0.85 to about 2.8 AU, one third full** |

The two curves in the figure are read from the vector graphics of their figure 9. Their sample is defined a little differently (brightness and 170 pc), so I trust factors of several, not of 1.5.

## Masses: which recipe made these pairs?

The light of a pair from the ultraviolet to the infrared, its distance and the size of its orbit together give both masses, with [cooling models](https://www.astro.umontreal.ca/~bergeron/CoolingModels/). On 300 made-up pairs the total mass comes back within 0.16 solar masses. Single white dwarfs give 0.60 in the same tables, as they should. For two pairs with published spectra ([Munday et al. 2024](https://arxiv.org/abs/2407.02594)) I get 1.15 against 1.19 +/- 0.06, and 0.94 (0.85 to 1.06) against 1.14 +/- 0.06.

![Mass of the younger white dwarf against separation.](figure3.png)

- **Stable transfer** strips a red giant slowly and stops when the core is bare. Core mass then fixes the separation (orange band, a factor 2.4 in period wide). 44 of 80 pairs lie above it with 95% confidence.
- **A common envelope** spends orbital energy to throw off the envelope. 45 of 80 pairs would need more energy than the orbit delivers at full efficiency (alpha times lambda above 1), among them 20 of 21 at 0.35 to 0.6 AU.
- **23 pairs exclude both.** Something in between must happen: an envelope that leaves with little shrinking of the orbit. The same problem is known for white dwarfs with ordinary partners at 100 to 1,000 days ([Yamaguchi et al. 2024](https://arxiv.org/abs/2405.06020)) and for the first transfer in close pairs ([Nelemans et al. 2025](https://arxiv.org/abs/2506.16832)).

This step assumes that the brighter, hotter star is usually the younger one and that single-star cooling holds for stripped stars. It is an inference, not a measurement.

**For LISA and supernovae.** None of these pairs will merge: the fastest needs more than 40 trillion years. Their use is as a test. Recipes that are tuned on close pairs must also leave about 1% of all white dwarfs with a partner at 0.1 to 0.6 AU and almost circular orbits there. The pairs are lighter than the resolved ones, 1.06 against 1.25 solar masses in total. About 14 of 80 should exceed 1.38, three of them with 95% confidence.

**One star that looked special and is not.** Gaia DR4 5681903877597244032 showed an orbit but no extra light, as if its partner were dark. It is a pair of 0.98 and 0.62 solar masses: a heavy white dwarf is small and faint, so the two together look like one normal star. A neutron star would move the light centre about four times more.

## What could still be wrong

- **Twins hide.** Two equal stars do not move their light centre. Filling the valley would take 20 to 30 extra pairs that are equal within a few percent, far more than the inner side shows, but light alone cannot exclude it.
- **The resolved pairs are far away.** Using them for the density expected at 1 AU assumes that nothing changes between 3 and 240 AU, where I have no data.
- **Separations** assume 1.24 solar masses in total; for the measured masses they shift by 5%.
- **Only the held-out test is blind.** The final table is not, and the edge at 0.85 AU was chosen after seeing the data.

## Files

`verify.py` repeats the counts and tests, downloads the epochs of all 106 pairs and 60 other stars again, repeats the searches, and refits masses with fresh cooling tables. `stars.csv.gz` has every star, `injections.csv.gz` every made-up pair, `masses.csv` the masses, `resolved_pairs.csv` the wide pairs, `ordinary_dwarfs.csv` the comparison orbits.
