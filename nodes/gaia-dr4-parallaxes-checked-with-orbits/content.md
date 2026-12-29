# Orbits of 36,600 giant stars confirm the Gaia DR4 parallax correction to 4 microarcseconds, without using any parallax as a reference

![Offset of the Gaia parallaxes measured with orbits](figure1.png)

## Result

Gaia measures distances through parallax, but its parallaxes carry a small common error. The distance scale of the universe, and with it the Hubble constant, depends on knowing this error. Here it is measured with the orbits of double stars.

When a star circles an unseen companion, Gaia sees the size of its orbit as an angle, and its velocities give the same size in kilometres. The two together are a distance that needs no parallax.

- **Gaia DR4 parallaxes as listed are too small by 54.2 microarcseconds**: +/- 0.4 from the statistics, +/- 3 from the spread between subsamples. The sample has 36,600 giants at G 5 to 14 and parallaxes of 0.3 mas and more.
- **After the correction that comes with DR4, 4.2 +/- 0.4 (+/- 3) are left over.** The correction is right to 7 percent for these stars, but slightly too strong.
- **The two orbit sizes agree in scale to about 0.1 percent.** This scale was left free in the fit. It came out as 0.9999 +/- 0.0004 with the listed parallaxes and 1.0008 +/- 0.0004 with the corrected ones; other choices of clipping and weights move it by up to 0.001.
- **The leftover grows with colour**, from 1.2 +/- 0.5 for the reddest giants to 6.3 +/- 0.8 for the bluest (right panel). About a quarter of this trend comes from the method; without that part it runs from 1.9 to 5.8.
- **It does not depend on the orbital period.** An apparent difference for short orbits is an artefact of the method (see below).

No fit is needed to see it: in eight separate parallax ranges the plain median gives 51 to 55 microarcseconds (left panel).

## What it means for the Hubble constant

For giants with the brightness and colour of nearby Cepheids (G < 11, wavenumber 1.42 to 1.50) the leftover is 7.9 +/- 1.1 if the scale is left free and 4.8 +/- 0.4 if it is fixed at 1. If the correction is used as it is, Cepheids in the Milky Way come out slightly too close, and the Hubble constant slightly too high.

An error of 4 microarcseconds changes the constant by 0.8 percent if these Cepheids are the only anchor. The range is 0.2 to 1.4 percent for leftovers of 1 to 8. This goes in the direction of the lower values, but it is far from the 8 percent of the Hubble tension. Published analyses use other anchors too, and most fit a remaining offset themselves, so the true effect on them is smaller.

## How it was measured

- **Stars:** the DR4 orbits that combine positions and velocities (253,233 in the main table). Kept are giants (absolute G brighter than 2.6, wavenumber below 1.50) with a total orbit error below 8 percent, periods up to 5 years but not 0.8 to 1.2, and predicted light of the companion below 4 percent.
- **Why giants:** light from the companion shrinks the orbit that Gaia sees and would mimic an offset. A giant outshines a normal companion by about a hundred times. The light expected from each companion was computed beforehand; the data want 0.89 of it.
- **Fair selection:** cuts use the average of the two orbit sizes, weighted so that its error is independent of their ratio.
- **Blind analysis:** a secret offset and a secret factor were added to the data until the cuts, the model and the pass mark (scale within 1 percent of 1) were written down.
- **Artificial data** with offsets of 0 and -60 give back 0.1 and -60.0.

## What could be wrong

- **Short periods seemed to disagree, and this is now explained.** Below 0.8 years (3,505 stars) the fit leaves -2.7 +/- 2.0, above 3 years 5.8 +/- 0.5. The first version of this node could not say why. The cause is the weighting: an orbit whose size is measured too large by chance looks more precise than it is and counts too much. This matters most for small orbits. Artificial data with the same leftover of 4.0 at every period give 0.2 and 4.5. With the scale fixed at 1 the match is closer: 0.3 and 4.5 expected, 0.1 and 4.0 found. Over all periods the effect cancels to within 0.1.
- **No other trace of the year or of Gaia's scanning pattern.** With the real observing times of 200 of the stars, errors of orbit size and parallax are unrelated on average at every period. Only within about 10 percent of one year do single stars become unreliable, and 0.8 to 1.2 years was left out from the start. Seventy-five narrow period ranges scatter as expected from their errors.
- **The +/- 3 was widened after the result was seen**, because of the short periods; the rule fixed in advance gave +/- 0.9. It is kept, because the sky and colour ranges still differ by this much.
- **The rest of the colour trend may also belong to the method** and not to Gaia. It does not follow from the predicted companion light.
- **Two choices were made after looking at the blinded data.** Stars bluer than 1.50 were removed because their fit was poor. A second sample of 2,778 dwarfs was dropped: it disagreed by 60 microarcseconds, because many of its companions are hidden close pairs that shine.
- **Dark companions of dwarfs are too few to measure the offset.** For the 26 whose companions are too heavy for any pair of normal stars, the orbit sizes agree with the giants to -0.2 +/- 0.6 percent.
- **Cepheids themselves are not tested.** They pulsate, and many are bluer than 1.50.

## What was known

- Orbital parallaxes from other instruments were compared with DR3 by Groenewegen (2023, arXiv:2210.14734) and Ding et al. (2025, arXiv:2502.08068). El-Badry et al. 2026 (arXiv:2608.06453) first used Gaia's own orbits. With 40 dark companions and their own velocities they found -36.2 +/- 5.3 microarcseconds for DR3. This node applies the idea to DR4, with giants in place of dark companions and about 900 times more systems.
- The DR4 correction comes from quasars and double stars (Lindegren et al. 2026). The DR4 binary paper (arXiv:2612.04623) compares parallaxes from orbit fits and from single-star fits of the same data, which cannot show a common error.
- A Flywheel node of 15 December 2026 ([95d83c0d](https://flywheel.paradigma.inc/node/95d83c0d-8cd4-4d5d-9200-6ea70648aa59)) finds with open clusters that the correction leaves about 6 microarcseconds for bright blue stars, and a Hubble constant 0.8 percent lower without that leftover (72.63 against 73.25). The direction is the same as here.
- On the same idea with DR4, one day before this node: B. Jordan ([Skydex, 22 December 2026](https://github.com/macrogrants/skydex/blob/main/findings/gaia-dr4-eclipse-photocenter-jupiter-audits.md)) compared 10,063 pairs of Gaia orbits and velocity orbits. That work shows that the table `nss_masses` contains the documented correction, a step of 57.7 microarcseconds, and that sizes agree better with it. It does not measure what is left over after the correction. After this node, C. Pyo ([Zenodo 25699679](https://zenodo.org/records/25699679), 28 December) finds with the velocity orbits of 7,403 giants that the correction holds to about 10 microarcseconds.
- Other checks of the DR4 parallaxes without orbits: Y. Ding ([Zenodo 24764616](https://zenodo.org/records/24764616), 3 December; quasars, wide pairs, clusters, model distances) and S. Russell ([Zenodo 25017533](https://zenodo.org/records/25017533), 9 December; the correction brings 9,996 quasars to +1.7 microarcseconds). Zenodo and the public collection Skydex were searched again by object and by topic on 29 December 2026.
- Standard candles (arXiv:2612.30241) leave +3.9 for red clump stars, +1.8 for RR Lyrae and +2.2 for Cepheids after the correction. That is the same answer from brightness instead of geometry. They also see an offset at the red end of 13 to 14 microarcseconds and suspect dust; orbits do not depend on dust, and show 3 to 5 between the reddest and the bluest giants used here.

## Files

- `stars.csv.gz`: the 36,600 giants and 26 dwarfs with all input values. `companion_light` is the predicted shrinking of the orbit (natural logarithm).
- `zplib.py`: the fit. `verify.py`: all numbers, then all orbits downloaded again.
