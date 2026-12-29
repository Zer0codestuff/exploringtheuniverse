# White dwarf partners are mostly at 1 to 5 AU while the other star lives, and mostly closer in after it dies

Every close pair of white dwarfs was once a white dwarf with a living star. When the living star swelled into a giant, it lost its envelope and the orbit changed. Models usually describe by how much with a free parameter.

Gaia DR4 shows both stages in our neighbourhood. I counted white dwarf partners around living stars and compared them with the [pairs of white dwarfs](https://github.com/Zer0codestuff/exploringtheuniverse/tree/master/nodes/white-dwarf-pairs-valley-at-1-au) I had counted before. A lack of white dwarf pairs near 1 AU was first claimed by [Korol et al. 2022](https://arxiv.org/abs/2203.03659), who explained it by the common envelope. New here is the comparison with the stage before. Large samples of white dwarfs beside living stars in DR4 were studied before us by [W. C. W. Fung](https://skydex.org/gaia-dr4-mass-transfer-conservation-bifurcation-bss-wd) (22 December 2026; 52,929 candidates, their masses, orbits and mass transfer), but without a rate per star or a comparison with white dwarf pairs. We found no earlier version of that comparison on arXiv, Zenodo or Skydex (29 December 2026).

**Result 1. The two distributions are turned around.** Around living stars of 1.1 solar masses, white dwarf partners are 13 times denser at 1.2 to 2.8 AU than at 0.2 to 0.6 AU. Among white dwarfs they are almost three times *rarer* at 0.85 to 2.8 AU than at 0.2 to 0.6 AU. The first half was predicted for new stars and confirmed.

**Result 2. Most close pairs were probably wider before, but this rests on which living stars stand for the dead ones.** If Sun-like stars stand for the stars that died, at least 80 to 87% of the close pairs were wider before. With stars of 1.35 to 1.9 solar masses, which are closer to the ones that died and have 2.6 times more partners than expected, the lower limit disappears. See the table below.

**Result 3. No single recipe fits.** One common-envelope efficiency for all pairs, one angular momentum recipe for all, or stable transfer for all: each fails over 0.1 to 7 AU.

![Density of white dwarf partners against separation, before and after the second star dies.](figure1.png)

## Counting white dwarfs around living stars

- **Hosts:** 113,534 main-sequence stars of 0.95 to 1.25 solar masses within 200 pc (called 1.1 solar masses below), binaries without a parallax in the main Gaia table included.
- **Companions:** all DR4 orbits from 18 days to 9 years whose companion would weigh 0.45 to 1.1 solar masses if it were dark. Most of these are ordinary dwarfs or pairs of dwarfs.
- **Light test:** a dwarf adds infrared light, a white dwarf does not. I compare 2MASS and AllWISE photometry with 6,894 quiet stars, which scatter by only 0.007 to 0.016 mag.
- **Independent check:** the light test never sees the shape of the orbit. Still, 65% of the companions it calls dark (p > 0.8) have an eccentricity below 0.15, against 10% of the rest. White dwarfs should have rounder orbits, because the pair already went through one mass transfer.
- **Second check, by motion:** old stars move faster. The companions called white dwarfs must belong to old systems, since the first star is dead. Their hosts (p > 0.7) move 1.45 +/- 0.06 times faster than matched single stars (expected: 1.2 to 1.4), hosts of ordinary companions 0.92 +/- 0.02 times. A wrong metallicity could fool the light test for old stars, so I repeated this without it: hosts of round orbits (e < 0.1, 0.85 to 4 AU) move 1.38 +/- 0.08 times faster, hosts of eccentric ones (0.3 to 0.7) 0.96 +/- 0.04 times.
- **Leak:** the count then uses light and eccentricity together. In realistic mixes of made-up companions it comes out about 16% too high, and I correct for this.
- **Completeness:** of 103 strong orbits found in my own blind search of other dwarfs, DR4 lists all 103 with the right period.

The result agrees with earlier work: about 0.4% of Sun-like stars have a white dwarf at periods of 100 to 1,000 days, as [Yamaguchi et al. 2025](https://arxiv.org/abs/2505.14786) derived from DR3.

## The held-out test

I wrote down three predictions for hosts at 200 to 278 pc before downloading them, and opened the result once.

| Prediction | Result for 140,790 new hosts | |
|---|---|---|
| Density at 1.2 to 2.8 AU at least 4 times that at 0.2 to 0.6 AU (one-sided 95%) | 11.0, limit 9.4 | passed |
| Same shape as inside 200 pc, p > 0.01 | chi2 4.1 for 7, p = 0.76 | passed |
| Eccentricity below 0.15 in more than 45% of the dark, less than 15% of the rest | 56% and 10% | passed |

**Not predicted:** the new hosts have 26% more white dwarfs per star. About 5% comes from hosts missing in the count. Part of the rest may come from the bright nearby stars, of which many have no usable infrared photometry; another version of the light test gives 11% more instead of 26%. The prediction left this factor free.

The predictions were in my log before the download. The file [heldout_prediction.txt](heldout_prediction.txt) (sha256 `5ccc51caa280d972a2785fdb74d0b798f30e519aa9a3a06608bf8d907c7d14a8`) also fixes the opening script. I took this hash only after the orbits were on disk, but before any new star was tested.

## Do the numbers add up?

To compare shares of living stars with shares of white dwarfs, one needs a factor R: how much more often did a star that *died* have a white dwarf partner than a star that still lives? I fixed R = 3.0 from a birth-rate model before the comparison. Afterwards I found that partners become more common with host mass (0.25, 0.44 and 0.63% for hosts of about 0.9, 1.0 and 1.2 solar masses at 0.5 to 4 AU), which calls for R = 4.6 (95%: 3.0 to 8.3). Both are shown.

No assumption is made about which parent became which pair. The lower and upper shrink factors come from using the closest or the widest parents available.

| Stars that stand for the parents | Pairs at 0.1 to 0.85 AU that were wider than 0.85 AU before | Mean shrink factor | Parents, % of white dwarfs |
|---|---|---|---|
| 1.1 solar masses, R = 3.0 (fixed in advance) | at least 87% (97.5% limit 75%) | 5.0 to 8.1 (3.2 to 11.3) | 1.9 (1.1 to 3.4) |
| 1.1 solar masses, R = 4.6 (measured) | at least 80% (62%) | 3.7 to 10.1 (2.5 to 13.0) | 2.9 (1.8 to 5.3) |
| 1.35 to 1.9 solar masses, R = 3.9 | at least 57% (**0%**) | 2.0 to 12.8 (0.9 to 15.2) | 6.5 (3.9 to 12.2) |

White dwarf pairs found at 0.1 to 7 AU: 2.1% of white dwarfs. In the first two rows parents and pairs balance within the errors.

![Share of stars with a white dwarf partner against separation for three groups of hosts.](figure2.png)

**The weak point.** The stars that died weighed about 1 to 2.5 solar masses, more than my main hosts. So I repeated everything for 16,299 hosts of about 1.35 to 1.9 solar masses, with the light test trained and calibrated for them.

- The *shape* agrees (p = 0.75; 0.14 in my first calibration of the leak, which gave smaller errors), with 10% of the partners inside 0.85 AU in both groups.
- The *number* does not. Partners are 2.6 times more common than around 1.1 solar mass hosts; the birth-rate model allows 1.0 to 1.4. Nearly circular orbits alone, without any light test, give 2.4 times, so the light test is not the cause.
- Perhaps many of these stars are heavy because they took mass from their partner. Then they are older than they look and should move faster. They move 1.68 +/- 0.17 times faster than single stars of the same colour and brightness. But a star with a white dwarf partner has outlived another star, so 1.2 to 1.4 is expected without any mass gain. This is a hint at 2 sigma, not a proof.
- The lower limit vanishes because the count at 0.1 to 0.35 AU is poor: tides make ordinary pairs circular there too.

## No single recipe

I sent the observed parents through three standard recipes, and gave each the most favourable choice of its parameter, R, the radius at which the transfer starts, the mass lost before, the masses of the dying stars and a shift of all separations (54 variants).

| One recipe for all pairs | 0.1 to 7 AU | 0.1 to 7 AU, 15% free error per bin | inside 2.8 AU | inside 2.8 AU, 15% error |
|---|---|---|---|---|
| Common envelope with one efficiency | < 1e-4 | < 1e-4 | 6e-4 | 7e-3 |
| Angular momentum recipe (gamma) | < 1e-4 | < 1e-4 | 9e-3 | 4e-2 |
| Stable transfer | < 1e-4 | < 1e-4 | < 1e-4 | 2e-3 |

These are chances from 20,000 made-up samples. **The comparison over 0.1 to 7 AU was planned first**, with R = 3.0 and without any favourable choices, and failed for all three. The favourable choices, the 15% error and the cut at 2.8 AU came later. The last column shows that the failure beyond doubt needs the pairs at 2.8 to 7 AU; without them it is about 2 to 3 sigma. All three leave too many pairs at 0.85 to 1.7 AU.

![Pairs found and pairs expected from three recipes.](figure3.png)

## Possible, but not shown

- **Two channels.** Stable transfer when the giant is less than about 1.5 to 2 times heavier than its partner, a common envelope otherwise, fits the separations. The masses of the younger white dwarf fit as well only if stars on the asymptotic giant branch are 1.5 to 2 times larger than in my formula. I added that freedom after seeing the mismatch.
- **Missing pairs.** If the heavier hosts are the right parents, pairs worth about 4% of all white dwarfs must have ended inside 0.1 AU or merged.

## What else could be wrong

- Parents with a white dwarf below 0.45 solar masses are not counted. Few orbits in that range are circular, so they should be rare, but I did not run the light test on them.
- Separations of parents and pairs come from different searches: the DR4 catalogue here, my own search of the epochs there.
- The recipes use simple formulas for the radius of a giant. Real stellar models could change the fits, which is why each recipe was allowed its best case.
- A second version of the light test, without the metallicities from Gaia, gives 10% fewer white dwarfs with the same shape. It is not part of `verify.py`.

## Files

`verify.py` trains the light test again, repeats the counts, the held-out test, the table, the motion check and the recipe fits, then downloads 1,200 orbits (main astrometric solution of each star), the photometry of 500 stars and the host count of one sky tile again. `companions.csv.gz` has every companion with its photometry, `quiet.csv.gz` the quiet stars, `hosts.csv` the host counts, `white_dwarf_pairs.csv` and `white_dwarf_masses.csv` the pairs of the earlier node, `R_draws.csv` the birth-rate models, `control_orbits.csv` the completeness check.
