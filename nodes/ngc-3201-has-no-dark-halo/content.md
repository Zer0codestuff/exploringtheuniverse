# The dark halo suspected around the star cluster NGC 3201 is not seen

Did globular clusters form inside their own small halos of dark matter? If so, stars far from the centre should still move fast. In 2019 Gaia DR2 data seemed to show this for NGC 3201: speeds stayed flat, at 3.5 +/- 0.9 km/s, out to the edge of the cluster ([Bianchini et al.](https://arxiv.org/abs/1912.02195)). A dark halo was one of the explanations discussed.

**Result: with Gaia DR4 the speeds fall outwards, as expected from the stars alone.** The spread drops from 2.89 +/- 0.07 km/s at 11 parsecs to 1.20 +/- 0.22 km/s at 64 parsecs.

**Dark mass inside 50 parsecs of NGC 3201: 31,000 +/- 29,000 solar masses, below 78,000 (95%).** The stars have 163,000. An undamaged halo of 100 million solar masses would put 155,000 to 1,030,000 there, depending on when it formed.

![Left: speeds against distance in NGC 3201, with models. Right: limits for six clusters](figure1.png)

*Left: the orange curve has a halo formed at redshift 6 (445,000 solar masses inside 50 parsecs) and stars of at least 130,000 solar masses. Right: blue bars end at the 95% limit.*

## Measured

| Distance from the centre (parsecs) | 11 | 15 | 21 | 30 | 39 | 51 | 64 |
|---|---|---|---|---|---|---|---|
| Spread of speeds (km/s) | 2.89 | 2.62 | 2.30 | 1.86 | 1.44 | 1.42 | 1.20 |
| Error | 0.07 | 0.09 | 0.07 | 0.08 | 0.11 | 0.15 | 0.22 |

- 2,597 member stars brighter than G = 18, chosen by position, motion, parallax, colour and quality of the measurement.
- Stars alone fit well: chi-square 14.9 for 14 values.
- Gaia DR3 gives the same falling profile with larger errors when it goes through the same code. So the flat profile of DR2 most likely came from its errors or from field stars.
- Beyond the edge of the cluster (100 parsecs) only 12 stars remain. Their spread, 2.1 +/- 0.6 km/s, agrees with both the old value and escaping stars, and decides nothing.

**One effect must be included.** A star slightly behind the cluster centre seems to move more slowly across the sky, because the whole cluster moves at 187 km/s. This adds false spread. Without the correction a false dark mass of 60,000 +/- 20,000 solar masses appears. [Yasin et al. (2026)](https://arxiv.org/abs/2612.27219) found the same effect independently for NGC 6397.

## Test with simulated clusters

Twelve simulated clusters on the orbit of NGC 3201 were given a hidden dark mass of 0 to 500,000 solar masses. The hidden values were opened after all fits were done.

| Hidden (thousand solar masses) | Fitted |
|---|---|
| 0 | 20 |
| 30 | 11, 33, 87 |
| 100 | 115 |
| 200 | 119, 144, 163, 184, 205 |
| 500 | 421, 532 |

The fits are nearly unbiased, but they scatter 1.46 times more than their own errors say. **All errors in this node are enlarged by at least that factor.** With it, 1 of the 12 limits lies below the hidden value (0.6 expected). No cluster with 100,000 or more was fitted below 115,000.

## Other clusters

The rule was fixed before the final fits: clusters that keep stars beyond 44 parsecs even at the point of their orbit closest to the Galactic centre. A first look at a fainter sample of five of them had already been taken.

| Cluster | Dark mass inside 50 parsecs (thousand solar masses) | 95% limit | Remark |
|---|---|---|---|
| **NGC 3201** | 31 +/- 29 | **78** | |
| NGC 6752 | 20 +/- 65 | 128 | |
| M5 | -31 +/- 80 | 131 | |
| 47 Tuc | -95 +/- 44 | 72 | poor fit (chi-square 35 for 16 values), so do not trust the limit alone |
| M3 | 145 +/- 128 | 355 | |
| M68 | 232 +/- 179 | 527 | |
| NGC 5024 | 739 +/- 767 | 2,000 | no useful limit |

The mean of the seven is 2 +/- 21 thousand solar masses, or 32 +/- 24 without 47 Tuc. `sample.csv` also lists seven clusters on tighter orbits, where the Galaxy may have stripped any halo.

**Three clusters show an excess in this table that is not dark matter or not usable:**
- **NGC 6397**: 276 +/- 71. Its outer stars are heated by the tides of the Galaxy. Simulated clusters without dark matter already give 63 on average. Yasin et al. also explain the outer excess without a halo that fills the cluster.
- **Omega Centauri**: 536 +/- 158, with a poor fit (chi-square 31 for 16 values). **This excess came from the analysis, not from the cluster.** The quality cuts remove more stars in the crowded inner part, so the assumed distribution of stars was too flat there. With complete star counts and the measured error factor of 2.1 for crowding, stars alone fit well (chi-square 9.5 for 16 values) and the dark mass is 79 +/- 142.
  A second test adds velocities along the line of sight for 2,181 stars and fits both kinds of motion together: 50 (-81 to 194). The Galaxy's tides fake a dark mass in this fit: 12 simulated clusters without any give 89 to 349, and 6 with a hidden 400 give 267 to 835. A value as low as 50 has a chance of 2% if the old figure of about 420 were true.
  Three cautions. The real cluster lies lower than all the simulations, so part of this strength is luck: a typical cluster without dark mass would only give a limit of 485. The first run of this fit had a fault that merged most distance bins, and gave 221 (56 to 372); the bins, and the way the limit is computed, were repaired after that number was seen. And the line-of-sight velocities alone decide nothing: they give 1122 (628 to 1711), where simulated clusters without dark mass give 562 with a scatter of 380.
- **NGC 7078**: 731 +/- 923. Also crowded (errors 1.8 times too small), no useful limit.

## What this means

Dark mass inside 50 parsecs for undamaged halos of the standard (NFW) shape with concentration 3.5, in thousand solar masses:

| Halo | Formed at redshift 3 | 6 | 10 |
|---|---|---|---|
| 100 million solar masses | 155 | 445 | 1,030 |
| 10 million | 67 | 184 | 403 |
| 1 million | 27 | 68 | 137 |

- NGC 3201 cannot now sit in an undamaged halo of 100 million solar masses, nor in one of 10 million formed at redshift 6 or earlier. NGC 6752 and M5 say the same with less margin.
- Small halos, about 1 million solar masses, remain possible.
- **The inner part of the halo must have survived.** At its closest point to the Galactic centre NGC 3201 still holds stars out to 82 parsecs, so the inner 50 are protected today. For NGC 6752 and M5 this boundary is at 45 to 47 parsecs. A cluster that once had a tighter orbit, or that lost its halo inside a parent galaxy, would escape this test.
- The result does not show that clusters were born without halos. It weakens one hint of a halo further, after the work of Wan et al. (2021).

## Limits

- The five blind simulations with a hidden 200,000 solar masses came back with 163,000 on average, about 20 percent too low.
- The fit assumes a round cluster in balance and dark mass that grows with the square of the distance.
- Other choices for NGC 3201 (error factors 1.0 to 1.3, G limits of 17.5 and 18.5, no quality cuts) give limits of 33,000 to 66,000 before the errors are enlarged. With G < 17 half of the stars are lost and the limit is 151,000.
- The same correction, complete star counts, was tried afterwards on the other clusters. NGC 3201 gives 9 +/- 24 instead of 31 +/- 29, so the limit gets stronger. M5 gives -79 +/- 73, NGC 6752 11 +/- 76, M3 82 +/- 128. The fit of 47 Tuc gets worse. The table keeps the values of the method that was tested with blind simulations.
- **Modified gravity is not tested.** One version (QUMOND) fits NGC 3201 as well as normal gravity, with 30% less mass in stars, because the pull of the Galaxy is too strong there.

## Already known

Upper limits on dark matter in nine nearby clusters exist from older data ([Reynoso-Cordova et al. 2022](https://arxiv.org/abs/2203.13735)), and NGC 6397 was studied with a more complete treatment of depth (Yasin et al. 2026). For NGC 3201, [Wan et al. (2021)](https://arxiv.org/abs/2102.01472) found a lower spread of line-of-sight velocities near the edge, still above their model of the cluster, and called a dark halo unlikely because of the cluster's long tidal tails. New here: the DR4 profile of its motions across the sky, a limit in solar masses calibrated with blind simulations, and one method for 16 clusters. Zenodo and the public collection Skydex were searched again by object and by topic on 29 December 2026; I found no DR4 work on a dark halo around this cluster.

## Check it

`python verify.py` downloads the stars around NGC 3201 from the public Gaia DR4 files, repeats the profile and the fit, and recomputes the simulation statistics, the means and the halo table (about 5 minutes). `--full` repeats all 16 clusters. The simulations themselves are given as a table (`mocks.csv`) and are not run again.
