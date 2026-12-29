# Open clusters keep their star pairs, globular clusters lost them

Globular clusters have six times fewer star pairs with periods of 0.4 to 30 years than the field around them ([node](../globular-clusters-lack-wide-binaries/content.md)). Is that true for all star clusters?

**Result: no. Open clusters keep their pairs, at every density, mass and age.** The companion rate in 528 open clusters and moving groups is 1.23 times that of matched field stars (95% interval 1.19 to 1.27). In 79 globular clusters it is 0.16 times the rate of halo stars (0.12 to 0.20).

**The density of today does not decide.** Between 3 and 60 solar masses per cubic parsec, open clusters have 1.21 (1.13 to 1.30) and globular clusters 0.37 (0.25 to 0.53).

**Mass at birth fits best. In these data age fits nearly as well, and only the cluster M71 separates them.** Published photometric pair counts of old clusters do separate them, and they favour mass.

![Companion rate against density today and mass at birth, and published photometric pair fractions](figure1.png)

## Measured

One code, one rule and one kind of artificial orbit were used on Gaia DR4 epochs of stars brighter than G = 16. The rule was fixed in earlier work on globular clusters.

| | Stars | Pairs found | Pairs expected at the field rate | Rate relative to the field (95%) |
|---|---|---|---|---|
| Open clusters | 51,274 | 5,364 | from 100,932 field stars of the same region, distance and brightness (9,435 pairs) | **1.23 (1.19-1.27)** |
| Globular M71, born with 170,000 solar masses | 231 | 11 | 13.2 | 0.8 (0.4-1.4) |
| Globulars born with 200,000 to 350,000 | 658 | 3 | 20.3 | 0.15 (0.04-0.38) |
| Globulars born with 350,000 to 1 million | 5,193 | 25 | 161 | 0.15 (0.10-0.22) |
| Globulars born with more than 1 million | 7,275 | 37 | 276 | 0.13 (0.09-0.18) |

**A prediction that was tested.** The mass limit was first seen in 51 globular clusters. M4 (too near) and very red stars had been left out of that sample. Before their counts were read, the prediction was written down: 0.13 of the field rate. M4 has 2 pairs among 627 giants where 48 are expected.
All left-out stars of clusters above 300,000 solar masses together have 10 pairs where 75 are expected (0.13).

**One step in one property, fitted to all clusters:**

| Property | Step at | Worse than birth mass by (log likelihood) | The same without M71 |
|---|---|---|---|
| Mass at birth | 280,000 solar masses | 0 | 0 |
| Mass today | 47,000 solar masses | 0.6 | 0.7 |
| Age | 12 billion years (globular or not) | 9 | -0.2 |
| Escape speed today | 8.4 km/s | 10 | 0.5 |
| Density today | 35 solar masses per cubic parsec | 21 | 14 |

## Age or mass? Three tests

**1. Published pair counts from photometry.** [Milone et al. (2012)](https://arxiv.org/abs/1111.0552) measured the share of pairs with a mass ratio above 0.5 in 59 globular clusters from their colours. They found that it falls with the luminosity, and so the mass, of the cluster. M71 has 11.0 +/- 0.8% between the core and the half-mass radius, one of the highest values.

- Among old clusters only, the share falls with birth mass (rank correlation -0.58 in 48 clusters, chance 1 in 100,000). The median is 10% below 250,000 solar masses and 2.6% above. **So age alone cannot be the cause, and this does not rest on M71.**
- The fall is smooth. A power law fits better than a step (by 2 to 17 in log likelihood). **The sharp step in the table above is therefore not supported as a real step.**
- [Ji & Bregman (2015)](https://arxiv.org/abs/1505.00016) report that core fractions fall with age. [Milone et al. (2016)](https://arxiv.org/abs/1510.05086) do not find that in 67 clusters.
- Caution: light clusters also lose single stars faster, which raises their share of pairs.

**2. The oldest open clusters.** Four open clusters older than 6 billion years (Berkeley 17, Collinder 261, NGC 188, NGC 6791) have 71 pairs where 56 are expected, 1.27 (0.94 to 1.70). Pairs do not fade away slowly with age.

**3. Stars of dissolved clusters.** Thin streams in the halo are the remains of clusters. Many were light and are as old as globular clusters. The groups and the expected numbers were written down before the search. Stream members are from [Ibata et al. (2024)](https://arxiv.org/abs/2311.17202) and [Balbinot et al. (2023)](https://arxiv.org/abs/2306.02756).

| Stream stars | Stars | Pairs found | Expected at the halo rate | Expected if like globular clusters |
|---|---|---|---|---|
| From light, dissolved clusters | 308 | 5 | 12.4 | 2.6 |
| Pulled out of living globular clusters | 259 | 2 | 7.8 | 1.2 |

**The light streams do not decide.** Five lies in the range that had been called undecided in advance. One stream (ED-2, 4.8 of the 12.4 expected pairs) was selected with a quality cut that removes most pairs.
A second search added 309 fainter stars (G = 16 to 17), with the expected numbers written down first: 3.5 pairs at the field rate, 0.8 if like globular clusters. **It found 5.** That looked like a decision for mass. But velocities show that two of the older pairs are not stream stars, and one of the new ones is in a list that is more than half wrong.
Without these and ED-2, 6 pairs are found where 10.1 are expected at the field rate: 0.65 of the field (0.25 to 1.30). The field rate is 7 times more likely than the globular rate (3 to 9, depending on the share of field stars), less than the factor of 20 asked for in advance. So the streams lean towards mass, and no more.
Stars pulled out of massive clusters lack pairs just as the clusters do: 0.26 (0.03 to 0.92).

## Inferred

**Break-up in dense birth clusters gives about the right mass.** Stars that pass close by tear pairs apart. How often depends on how dense the cluster was when young. A relation from [Marks & Kroupa (2012)](https://arxiv.org/abs/1205.1508) gives the size at birth from the mass. Such a cluster then expands slowly.
Three-body simulations give the share of pairs that survives.

- The best fit needs birth clusters 1.2 to 1.6 times larger than that relation, which is about its stated uncertainty. A cluster of 300,000 solar masses was then born with half its mass inside 0.6 to 0.8 parsecs, at 140,000 to 280,000 stars per cubic parsec.
- The model gives a smooth fall: almost no loss below 10,000 solar masses, half near 150,000, nearly all above 1 million. For M71 it predicts 0.55.
- About 8% of the stars must have escaped the dense phase. Otherwise the heaviest clusters would have no pairs at all.
- It is not a perfect fit. It predicts that pairs above 4.5 years are 11 times rarer than in the field, while 5.5 (3.7 to 8.4) is measured.

**This changes the balance between two explanations.** Either globular cluster stars were born with few companions, or a dense early phase removed them. The second now explains, without a new ingredient, at which mass the change comes. The first is not excluded.

**Second-generation stars explain only part of it.** Globular clusters contain stars born in a second, chemically different generation, which have the fewest pairs. M71 has the largest share of first-generation stars, 62%, among the well measured clusters ([Milone et al. 2017](https://arxiv.org/abs/1610.00451)).
But first-generation stars in the other clusters also have only a third of the field rate. With M71's mix this gives 3 pairs. It has 11 (chance 0.03%).

## Attempts to break it

- **Pairs pushed out of the member lists.** The orbit of a pair disturbs its measured motion. Members were selected in a wide window of 6 km/s; 98% of the artificial pairs that can be detected stay inside.
- **Field stars in the member lists.** Their share is measured in a ring around each cluster (17% on average) and corrected. With less than 5% contamination the rate is 1.25 (1.11 to 1.41).
- **Different stars.** Giants older than 1 billion years in rich open clusters, the stars most like those in globular clusters, have 1.25 (1.05 to 1.47).
- **Lost pairs.** The main table `gaia_source` gives no proper motion for stars that DR4 solved as accelerating. A member list made from it would have lost 2,214 of the 5,364 cluster pairs and 4,074 of the 9,435 field pairs. These lists use my own fits to the raw epochs, so nothing was lost. The globular and halo lists did use the main table; their 2 and 24 lost giants were put back with the same cuts, which moved the globular rate by less than 3%.
- **Quality cuts.** Gaia DR4 has no RUWE value for stars that it solved as pairs, so a cut on it would remove them. No such cut was used for the clusters. With one, the globular deficit hardly changes (5.6 to 6.1).
- **M71 as a polluted sample.** Its star counts fall by a factor of 300 per area from the centre to the edge, so field stars cannot supply 11 pairs.
- **Raw data again.** `verify.py` fetches the raw epochs of all 858 giants of M71 and M4 and finds the same 13 pairs and no other. For the open cluster samples it finds 199 of 200 pairs again and no new pair among 200 other stars, for the streams 7 of 7 and none among 60. New artificial orbits put into raw data are found at the same rate as in the tables (0.410 against 0.415).

## Limits

- M71 was noticed after the fit. The chance that it follows the other globulars is 1 in 100,000, or about 1 in 1,000 after allowing for 79 clusters.
- No other light globular cluster has enough stars brighter than G = 16. IC 1276 and NGC 6366 (280,000 and 300,000 solar masses) have 3 pairs together where 11 are expected.
- Masses at birth are estimates: published models for globular clusters, and a standard formula for the mass loss of open clusters (Lamers et al. 2005).
- The photometric pairs include orbits much tighter and wider than those searched here. They test the trend with mass, not the size of the shortage.
- The excess of 23% over the field should not be over-read. It is larger in the inner parts of clusters (1.32) than outside (1.10), as expected if heavy pairs sink inwards, and small mismatches of the field stars can add to it.
- The relation of Marks & Kroupa was itself derived in part from pairs in nearby young clusters.

## What was known, what is new

Known: the low rate in globular clusters from [velocities](https://arxiv.org/abs/1509.05014), its fall with cluster mass from photometry (above), and the [similar photometric pair share](https://arxiv.org/abs/2609.19847) of all open clusters. Much wider pairs, 300 to 3,000 times the Earth-Sun distance, [are rare in dense open clusters](https://arxiv.org/abs/2006.06679).
That light, dissolved clusters should have kept pairs [was proposed in 2026](https://arxiv.org/abs/2610.30264) from chemical traces of mass transfer.

New: orbits of 0.4 to 30 years instead of colours; one scale from the loosest groups to the densest globulars, tied to field stars; the birth density that would explain the mass at which pairs vanish; and the first count of orbits in halo streams that I know of. Zenodo and the public collection Skydex were searched again by object and by topic on 29 December 2026. L. Griffin announced a DR4 test for dark companions of cluster members before the release ([Zenodo 24354087](https://zenodo.org/records/24354087)); I found no result of it yet.

## Next test

Velocities for the three pairs in light streams that have none (in Leiptr, New-7 and Hrid, all near G = 16) are cheap to get, but would raise the factor only to about 12. A decision needs more members of light streams within 2 kpc.

## Files

`open_stars.csv.gz`, `globular_stars.csv.gz` and `stream_stars.csv.gz` (every star searched), `stream_stars_faint.csv` (light streams to G = 17, with membership), `open_clusters.csv`, `globular_clusters.csv`, `halo_field.csv`, `photometric_fractions.csv` (values of Milone et al. 2012), `survival.csv` (three-body results), `neighbours.csv.gz`, `lib/` (code). `verify.py --quick` recomputes all numbers from the tables, `verify.py` also repeats the search on raw epochs.
