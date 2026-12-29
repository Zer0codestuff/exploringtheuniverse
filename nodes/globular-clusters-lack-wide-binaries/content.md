# Star pairs that nothing disturbs are missing from globular clusters too

Stars often come in pairs. In a globular cluster, passing stars can tear apart a loose pair, but a tight pair in the quiet outer parts should survive for longer than the age of the Universe.

**Result: those safe pairs are missing.** Of the pairs that are tightly bound everywhere in their cluster and meet fewer than 0.3 stars closely in 12 billion years, 24 are found where 95 are expected from giants of the Galactic halo.

**All pairs together:** giants in globular clusters have 6.2 times fewer companions with periods of 0.4 to 30 years than halo giants (95% interval 4.8 to 8.2).

![Companion rates against period, by origin of the star, against the number of close encounters, and one orbit checked with velocities](figure1.png)

## What was known and what is new

Velocity surveys already showed that cluster giants have few companions: about 2.2% against about 16% for metal-poor field giants ([M22, 1996](https://arxiv.org/abs/astro-ph/9605013); [ten clusters, 2015](https://arxiv.org/abs/1509.05014)).
They also found fewer in the second generation of cluster stars. The size of the shortage is therefore not new.

New here: one method for cluster and field stars, 51 clusters at once, orbits instead of velocity scatter, and a test of pairs that hardly ever meet another star. Zenodo and the public collection Skydex were searched again by object and by topic on 29 December 2026; they hold no count of such orbits in globular clusters.

## Measured

One code was run on the raw Gaia DR4 epochs of all samples. The main comparison sample is giants that orbit the Galaxy backwards, so that no disc star is among them.

| | Cluster giants | Halo giants, backward orbits | Fast field giants, matched in brightness and distance |
|---|---|---|---|
| Stars searched | 9,973 | 10,665 | 10,916 |
| Pairs found | 63 | 553 | 595 |
| False detections expected | 1.7 | 10.3 | 13.0 |
| Rate per star per decade of period, corrected for missed pairs | **1.35 +/- 0.17%** | **8.49 +/- 0.37%** | 9.35 +/- 0.39% |
| Field over clusters | | **6.2 (4.8-8.2)** | 6.9 (5.3-9.1) |

The rate is for companions of 0.1 to 0.8 solar masses. One third of the third sample turned out to be thick-disc stars, so it is now the second line. The backward sample contains 7,926 stars that were searched only after the first result was written down. They alone give 6.3.

**A trap in DR4.** The main table `gaia_source` gives no proper motion for stars that DR4 solved as accelerating or as a poorly constrained orbit, so any cut on motion silently drops these pairs. They were put back from `all_source_astrometry` with the same cuts: 1 cluster giant and 33 field giants, nearly all of them pairs. The ratio was 6.1 before.

**The shortage does not depend on the period between 0.4 and 30 years.** The ratio is 7.3 (4.3-13), 5.3 (3.5-8.3) and 5.8 (4.0-8.8) for fitted periods below 2.2, 2.2 to 4.5 and above 4.5 years.

**Velocities give the same answer.** A separate search of 3 million DR4 epoch velocities finds 6 cluster orbits with periods of 146 to 2,000 days where 32 are expected. The official DR4 orbit tables, reweighted to the same stars, give a ratio of 7.0 both for
astrometric orbits (23 cluster giants, 264 field giants) and for spectroscopic orbits above 146 days (6 and 55).

**The two generations differ.** Cluster stars come in two chemical generations. Where spectra tell them apart, the first has 2.9 +/- 0.7% per decade and the second 0.55 +/- 0.27% (17 and 4 pairs). Ultraviolet colours of 5,012 stars, mostly others, point the same way (ratio 2.9, 1.2 to 7.4).
Even the first generation has about three times fewer pairs than the halo.

**Stars believed to have escaped from clusters lie in between.** Some field giants are rich in nitrogen like second-generation cluster stars. Of 252 such stars ([APOGEE](https://arxiv.org/abs/2112.02026) abundances), 23 have a companion, the same share as among 1,696 normal giants. But they are two groups:

- **28 are also rich in cerium: 10 pairs.** Cerium is made in dying giant stars. The companions weigh 0.4 to 0.9 solar masses in the orbits that are well measured, as white dwarfs do. The nitrogen of these stars most likely came from the companion.
- **179 have normal cerium: 8 pairs,** 4.5 +/- 1.6% per decade. The cluster rate predicts 2.4 pairs and the rate of the normal giants 15. About half of these stars could be escaped cluster stars.
- For 45 stars cerium is not measured (5 pairs).

A [velocity study (2026)](https://arxiv.org/abs/2608.03288) had found equal shares of closer pairs in nitrogen-rich and normal giants, without this split. A later test with new stars confirmed the many companions of the cerium-rich kind ([node](../nitrogen-rich-giants-two-origins/content.md)).

**No part of the halo lacks pairs.** Stars from the Gaia-Sausage-Enceladus merger, the inner halo, fast backward orbits and the most metal-poor giants all had 7.9 to 9.2% (before the 24 lost backward giants were put back).

**Pairs that should be safe.** Each cluster was modelled with its published mass, size and central density. The models reproduce the measured central speeds within about 10%. For each star the density was averaged over the orbits it can have, not taken where it is now.

| Pairs counted | Found | Expected at the halo rate |
|---|---|---|
| At least 10 times harder than the break-up limit, fewer than 0.1 close encounters | 10 | 43 |
| At least 3 times harder even at the cluster centre, fewer than 0.3 close encounters | 24 | 95 |
| The same, if all stars had mixed completely through the cluster | 24 | 55 |

A close encounter is a star passing within twice the size of the orbit, counted over 12 billion years.

The safe pairs are 4.0 times too rare (95% interval 2.7 to 6.2), all other pairs 7.5 times. The difference has a chance of 1 percent, or 9 percent without M71, which holds 7 of the 24. With complete mixing it is 2.3 against 8.5. So the shortage does not need encounters today, but surroundings may still have made it stronger.

## Inferred

- **The clusters as they are today did not remove these pairs.** This holds for average orbits and even for complete mixing.
- **Uniform destruction in a denser past does not fit either.** Three-body simulations show that encounters always remove wide pairs before tight ones. A past dense enough to remove 5 of 6 pairs would leave a ratio of about 3 below 2.2 years and 10 to 40 above 4.5 years. The measured ratio is flat.
- **Two pictures remain.** Cluster stars were born with few companions at all separations, or about five of six stars passed through a phase so dense that nearly every pair was removed, while the rest never did. The second needs density times duration above
  about 5e14 stars per cubic parsec times years, for example a million stars per cubic parsec for 500 million years. The clusters as they are today reach less than a hundredth of that over 12 billion years and would keep 91 to 100% of the pairs.
- **What the second picture says about birth.** With a simple rule for how clusters expand, a cluster born with a million solar masses must have had half of its mass inside about 0.9 parsecs, and one with 300,000 inside about 0.3. That is a surface density of 300,000 to 800,000 solar masses per square parsec,
  several times the roughly 100,000 reported for the young clusters that JWST sees in the early Universe ([Cosmic Gems, 2024](https://arxiv.org/abs/2401.03224)). This is an estimate for one of two pictures, not a measured birth density.

- **Many nitrogen-rich field giants can be escaped cluster stars, but not all.** The cerium-rich ones were most likely enriched by a companion. The others have fewer pairs than normal giants (chance 3%) and more than cluster stars (chance 0.3%).
- **Few halo stars can be former cluster stars that lost their pairs there.** If all stars started with the rate of thick-disc giants (10.5%), at most 34% of the backward halo (95% limit) can be such stars. The limit depends on that assumption.

## Attempts to break it

- **Stars scattered into the field sample by their own orbits.** Artificial orbits were put into 17,000 field giants inside and outside the sample and the whole selection was repeated. As many enter as leave: the correction is 1.002 +/- 0.025. For clusters 99.4% stay members.
- **Metallicity.** At equal metallicity 373 pairs are expected in clusters and 61 found (ratio 6.1). The field rate does not change with metallicity.
- **Size of the giants.** Below the horizontal branch, where giants have only 4 to 8 solar radii, the ratio is 5.4 (2.9-11.1).
- **Speed.** The field rate is 9.6, 9.5, 9.4 and 7.8% for sideways speeds of 200-250, 250-300, 300-400 and above 400 km/s.
- **Missed pairs.** Official DR4 orbits used as artificial signals, with new code, change the ratio of the search efficiencies by 2%.
- **False orbits.** An orbit seen on the sky predicts how the velocity must change. Of 26 cluster pairs that DR4 velocities can test, 25 follow the prediction.
- **Crowding.** All transits with a catalogued neighbour inside the window were removed. Artificial orbits went into the real cluster data.
- **Hidden quality cuts.** DR4 gives no RUWE value for stars that it solved as pairs. No RUWE cut was used. If all such stars were dropped, or a DR3 cut of 1.4 applied, the ratio stays at 5.6 to 6.0.

## What could still kill it

- The encounter numbers rest on today's cluster models. Clusters that lost most of their mass were denser once. That is the second picture above, not an error, but it cannot be excluded.
- Periods below 146 days are undecided: no safe cluster orbit is found where 2.7 are expected. If tight pairs turned out to be normal, destruction would be favoured again.
- The absolute rates depend on the assumed companion masses and orbit shapes (by 20% or more). The ratio does not, as long as both samples share them.
- Clusters differ. M71 (NGC 6838) has 11 pairs where the average predicts 2 and is compatible with the field. It was born with the lowest mass of all of them. [Another node](../open-clusters-keep-their-star-pairs/content.md) follows this up.

## Tried and not claimed

Trends with the speed or density of today's clusters are not significant once nine tested properties are counted.

## Files

`stars.csv.gz` (every star searched), `binaries.csv` (all 1,072), `injections_recovered.csv.gz`, `velocity_orbits.csv`, `velocity_rates.csv`, `velocity_test.csv`, `nitrogen_rich.csv`, `nitrogen_rich_orbits.csv`, `neighbours.csv.gz`, `lib/` (code). `verify.py --quick` recomputes all rates from the tables.
`verify.py` also fetches the raw epochs of all 1,072 pairs and 300 other stars and repeats the search.
