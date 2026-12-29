# Triple stars are aligned when compact, and the alignment fades as the ratio of their periods grows

In a triple star, a close pair orbits a third star. Whether the two orbits lie in the same plane records how the system formed. Gaia DR4 now gives the outer orbit of thousands of pairs that also eclipse. Eclipses mean that we see the inner orbit nearly edge-on, so if the planes are aligned, the outer orbit should look edge-on too.

That compact triples in Gaia DR4 are mostly aligned was shown before us: Paliwal measured full three-dimensional tilts of 399 compact triples on 3 December 2026 and found 41.6% within 15 degrees, against 1.7% by chance [7]. An excess of edge-on outer orbits is also published [1, 2]. Here we turn it into a measured tilt distribution over almost three decades of period ratio, using our own fits to the raw Gaia epochs of 7055 eclipsing pairs and 5500 control orbits.

![Alignment against period ratio, and the eclipse-depth test](figure1.png)

*Left: share of triples aligned within 20 degrees, beyond what random orientations give. Numbers are systems per bin. Right: outer inclinations at period ratios of 200 to 3200, divided by those of the controls.*

## Result

| Outer / inner period | Systems | Aligned share beyond chance | Same, controls | All tilts below 40 deg (random: 23%) |
|---|---|---|---|---|
| 10 to 100 | 131 | 84 +- 4% | 4% | 97 +- 3% |
| 100 to 200 | 215 | 61 +- 5% | 8% | 71 +- 6% |
| 200 to 400 | 925 | 39 +- 3% | 3% | 55 +- 4% |
| 400 to 800 | 1589 | 35 +- 3% | 2% | 56 +- 2% |
| 800 to 1600 | 1562 | 31 +- 3% | 4% | 55 +- 3% |
| 1600 to 3200 | 1548 | 27 +- 3% | 3% | 56 +- 4% |
| 3200 to 10,000 | 1085 | 13 +- 3% | 4% | 40 +- 5% |

- **Compact triples are flat.** Below a period ratio of 100, most systems are aligned within 20 degrees, and we find no sign of tilts between 60 and 120 degrees. Opposite directions of rotation cannot be told apart here.
- **Some alignment survives far out.** About a quarter of triples are still aligned beyond chance when the outer period is 2000 times the inner one. Beyond 3200 the signal is weak.
- **The ratio is not the whole story.** Alignment falls with outer period and with the mass of the inner pair, and rises with inner period. Fitting these three separately improves the log likelihood by 51 over the ratio alone. Per factor of ten, the logit of the aligned share changes by -2.7 +- 0.2, -3.5 +- 0.4 and +1.5 +- 0.2.
- **The third star's mass hardly matters.** The share is about the same for dark-equivalent masses from below 0.3 to above 1 solar mass. These masses assume a dark companion, so they are lower limits for most systems.

## The decisive test

Gaia may favour some outer inclinations, and that could imitate an edge-on excess. But Gaia's preference cannot know how the inner pair is tilted. Eclipse depth does: a deep eclipse needs an almost exactly edge-on pair, while a shallow one allows 20 degrees or more.

If the planes are aligned, deep eclipses should therefore come with outer orbits close to edge-on, and shallow eclipses should spread them out. That is what we see. Using each pair's own depth fits better than depths shuffled among pairs of similar period ratio, by 144 in log likelihood.

The same signal shows without any model of the eclipses. In each of the seven ratio bins, pairs with deeper eclipses have outer orbits closer to edge-on (rank correlation -0.09 to -0.21, chance 2% down to 2 in 10^14 per bin). The controls, given the same depths, show nothing (all chances above 14%).

This also offers an explanation for an earlier puzzle. One study found that the edge-on excess grows with eclipse depth and could not exclude a selection effect [2]. Alignment predicts that growth.

## Checks

- **Controls.** The control orbits have no known eclipsing pair and match the triples in period, significance and size. They went through the same fitting code, and each borrowed the inner tilt of its matched binary. They show 2 to 8% alignment, which is the level of systematic error.
- **Recovery.** Simulated populations with 0, 20, 30 and 70% of extra aligned systems came back within 3 points in the two larger bins tested. In the smallest bin (131 systems), random systems returned about 10 points too much.
- **Wrong eclipse periods.** If Gaia lists a false short period, the eclipsing pair and the Gaia orbit can be the same binary, which is always edge-on. This happens. None of the 19 systems with a ratio below 10 that we checked was confirmed by TESS, and we exclude them all. From 10 to 200 we use only systems whose inner period TESS confirms. Above 200, TESS confirmed 130 of 147 randomly chosen bright systems, and 9 of the other 17 are ambiguous. The unconfirmed ones are edge-on about as often as the confirmed (35% against 30%).
- **Assumptions.** Changing the third star's light from none to 70% of the total, or stellar radii by 15%, moves the share of tilts below 20 degrees by at most 6 points.

## Limits

- The inner tilt comes from a simple model of two discs. After fitting periods and masses, some dependence on eclipse depth remains (+0.9 +- 0.2 per factor of ten), so the model is not perfect.
- Eclipsing pairs are close pairs, mostly below 3 days. Wider inner pairs may behave differently.
- We measure alignment only up to a mirror ambiguity: orbits turning in opposite directions look the same.

## Relation to earlier work

The direction of the trend was known. Tokovinin (2026) found more alignment in compact triples and around less massive stars, from 278 resolved triples and 371 with eclipsing pairs [3]. Borkovits and co-workers found a second group near 40 degrees among 62 Kepler triples [4]. A Zenodo record finds an edge-on share within 5.7 degrees of 32% for ratios below 300, against 9% in controls [1]. Another measures full three-dimensional tilts for several hundred compact triples (492 systems in the version of 21 December 2026), finds most of them aligned, and lists eleven retrograde candidates [5].

Two studies appeared with or after ours. Fung (22 December, the same day) finds that alignment decays from compact to wide systems in 2,333 triples with two Gaia orbits [8]. Mitra and Cao (26 December) study 929 such systems [9]. Both use Gaia's own orbits of the inner pair, not eclipses, so they are independent of our method.

As of 29 December 2026 we found no earlier work (searched: Zenodo, Skydex, arXiv, Flywheel) with the tilt distribution by period ratio up to 10,000 with controls fitted by the same code, the eclipse-depth test, and the separate effects of the two periods and the mass.

## Method

We refitted the raw epochs of 7923 outer orbits of the DR4 catalogue, with the light wobble of the inner pair as an extra term, and kept orbits that recover the catalogue period within 10%. For each pair we simulated eclipses to find the inner tilts that give its depth. We then projected six classes of tilt through the unknown node, the measurement error and Gaia's inclination preference taken from the controls, and solved for their shares. `verify.py` repeats all of this from the tables in `data/` in about three minutes. `verify.py --raw` compares 300 random orbits with the Gaia archive.

## References

1. Hierarchical triples among Gaia DR4 eclipsing binaries: doi:10.5281/zenodo.25456684
2. Edge-on outer orbits of Gaia DR4 eclipsing binaries: arXiv:2612.32025, data and later version doi:10.5281/zenodo.25366162
3. Tokovinin 2026: arXiv:2601.05006
4. Borkovits et al. 2016: arXiv:1510.08272
5. Phase-locked along-scan astrometry in Gaia DR4: doi:10.5281/zenodo.25488115
6. Gaia DR4 (ESA/DPAC); TESS light curves from MAST
7. Paliwal 2026, Skydex: https://skydex.org/tyc-4192-01243-1
8. Fung 2026, Skydex: https://skydex.org/gaia-dr4-3d-triple-architecture-zlk-transition
9. Mitra and Cao 2026: doi:10.5281/zenodo.25660628
