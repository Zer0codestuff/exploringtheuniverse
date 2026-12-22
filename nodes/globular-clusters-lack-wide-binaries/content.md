# Globular clusters lack about six of every seven wide binaries

Stars often come in pairs. In a globular cluster, passing stars can tear apart a loose pair, so clusters are expected to lose their widest binaries. Velocity surveys of single clusters
have long found few binaries ([M22, 1996](https://arxiv.org/abs/astro-ph/9605013); [ten clusters, 2015](https://arxiv.org/abs/1509.05014); [close binaries with Gaia, 2025](https://arxiv.org/abs/2507.00131)).
What was missing was one measurement for many clusters and a matched field sample, at separations of about 0.6 to 10 AU, where theory says some pairs should survive and others not.

**Result: giants in globular clusters have 6.9 times fewer wide binaries than halo field giants (95% interval 5.3 to 9.1).**

**The surprise: the pairs that should survive are missing too.** Tightly bound pairs in quiet outer regions are as rare as loose ones.

![Rates in clusters and field, rates against how tightly the pair is bound, and two orbits checked with velocities](figure1.png)

## Measured

One code was run on the raw Gaia DR4 epochs of both samples. The field giants are halo stars (sideways speed above 200 km/s) from the same sky files, matched in G magnitude and distance (2.2 to 9 kpc).

| | Clusters | Halo field |
|---|---|---|
| Giants searched | 9,972 in 51 clusters | 10,902 |
| Binaries found | 62 | 583 |
| False detections expected (sign flips) | 1.7 | 13.0 |
| Rate per star per decade of period, corrected for missed ones | **1.33 +/- 0.17%** | **9.17 +/- 0.39%** |

The rate is for companions of 0.1 to 0.8 solar masses and periods of 0.4 to 30 years. The efficiency comes from 79,272 artificial orbits added to the real data of the same stars.

| Split | Field / clusters (95% interval) |
|---|---|
| Fitted period below 2.2 yr / 2.2 to 4.5 yr / above 4.5 yr | 7.5 (4.4-13.7) / 6.2 (4.1-9.8) / 6.6 (4.5-10.0) |
| Inside 1 / 1 to 2 / 2 to 3 / beyond 3 half-light radii | 4.2 (2.6-7.3) / 12.3 (6.8-24.8) / 7.0 (4.3-12.4) / 5.9 (3.7-10.1) |
| Clusters with central speeds below 5 / 5 to 9 / above 9 km/s | 3.3 (2.2-4.9) / 19 (9-47) / 7.5 (5.1-11.3) |

**Clusters differ.** M71 (NGC 6838) has 10 binaries where the cluster average predicts 2.0 (chance 2.6e-3 after allowing for 51 clusters). Its rate, 6.8 +/- 2.1%, is compatible with the field.
47 Tuc has 1.1 +/- 0.3%, omega Centauri 1.5 +/- 0.4%, NGC 6397 0.2 +/- 0.2%.

**The binaries are real.** An orbit seen on the sky predicts how the velocity of the star must change, with no free amplitude because the distance is known. DR4 epoch velocities can test 26 cluster binaries
to 0.3 or better (22 of the 62, and 4 found by the same search in clusters outside the matched distance range). 25 match (observed over predicted amplitude between 0.66 and 1.36, mean 0.95 +/- 0.03). One in omega Centauri does not and is probably one of the 1.7 false detections. With shuffled velocities only 9% would match.

The same test on 44 field binaries gives 38 matches. All 21 orbits that are clearly tilted (cos i below 0.5) match. The failures are orbits seen closer to face-on, where the velocity change is small and its prediction uncertain.
If all six were false detections, the ratio would drop from 6.9 to 6.2.

## Inferred

- **Encounters at the present place of these stars did not remove them.** For each star the number of close encounters (inside twice the orbit size) in 12 billion years at its present place was estimated. Among pairs bound at least ten times more
  tightly than passing stars can break on average, with fewer than 0.1 such encounters, 13 are found and 76 expected at the field rate.
- **So the shortage is old.** Either cluster stars were born with fewer companions, or most pairs were destroyed or tightened out of the period range when the clusters were young and much denser. These data do not
  separate the two. They do rule out that the present size and density of the clusters explain the shortage, unless most of these outer stars pass through the core often.
- **Most halo field giants did not come from clusters like today's**, or they would share the shortage. Smaller clusters like M71, now dissolved, remain possible.

## Attempts to break it

- **Efficiency in crowded fields.** Artificial orbits went into the real cluster data, including all transits disturbed by neighbours. The ratio is 9.5 for bright, 7.3 for middle and 4.7 for faint stars; the 95% intervals overlap.
- **Blends.** Gaia's own flag misses neighbours that line up with the scan direction. All transits with a catalogued neighbour inside the window were removed, and scan-angle patterns were fitted away in every test.
- **Thresholds and membership.** Looser and tighter limits, velocity-confirmed members only, no membership refinement, orbits below 4 years only, only the cleanest stars, field stars split by speed, and leaving out omega Centauri, 47 Tuc or M71: the ratio stays between 6.1 and 9.7.
- **Binaries lost in the selection.** The parallax cut removes 74 of 8,559 stars that are members by motion and velocity, mostly clear foreground stars.
- **A check without astrometry.** The scatter of DR4 velocities, sensitive mostly to periods below about a year, shows 2.2 to 4.7 times fewer variable stars in clusters where velocities are precise. Where they are imprecise the test has no power (ratio 1).
- **Companion masses.** With white dwarfs only, light, heavy or mixed companions the ratio is 6.8 to 7.2. The orbit sizes for a given period, which measure the companion mass, are alike in both samples (same median, KS p = 0.53).
- **Known orbits.** 21 of the 62 cluster binaries are in the official DR4 table of orbits. For the 16 with periods below 4 years the periods agree within 8%.

## What could still kill it

- The encounter estimate uses the projected radius and a simple density profile. Stars on elongated orbits have visited denser regions.
- "Halo field" is a mixture selected by speed. If its giants were far more binary-rich than the population in which clusters formed, the comparison would overstate the loss.
- The absolute rates depend on the assumed companion masses (field 6 to 30% per decade for only heavy or only light companions). The ratio does not, as long as both samples share the same mix. Hiding the effect would need
  heavy companions in the field and light ones in clusters, which the signal sizes do not show (below).

## Tried and not claimed

The first idea was that the rate falls with the speed of the stars in a cluster. It does not (change of -0.38 +/- 0.50 in ln rate per factor of ten in speed, over all distances). A fall with central density looks like 4 sigma, but with nine cluster properties
tested the chance is 9%, so it is not claimed.

## Files

`stars.csv.gz` (every star searched), `binaries.csv` (all 645), `injections_recovered.csv.gz`, `neighbours.csv.gz`, `lib/` (code). `verify.py --quick` recomputes the rates from the tables. `verify.py` also fetches the raw epochs of all 645 binaries
and 300 other stars again and repeats the search (last run: 645 of 645 confirmed, 0 of 300 others). `verify.py --full` repeats it for every star.
