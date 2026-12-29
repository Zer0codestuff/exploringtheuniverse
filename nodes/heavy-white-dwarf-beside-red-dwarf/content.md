# A heavy white dwarf, 1.1 to 1.3 solar masses, seen directly on an eccentric orbit around a red dwarf

![Left: Swift image at 200 nm. Middle: wobble of the red dwarf. Right: mass of the hidden star.](figure1.png)

*Left: in the ultraviolet the red dwarf's place outshines a hot white dwarf next to it. A red dwarf alone would be invisible here. Middle: the hidden star pulls the red dwarf around. Right: its mass from its brightness and distance alone (orange), and with the orbit added (blue). The curves stop at 1.33, where these white dwarf models end.*

## Question

Gaia DR4 lists many stars that circle a dark companion of 0.95 to 1.4 solar masses. Their orbits are eccentric, while companions below 0.9 have round ones. The GAMS catalogue (arXiv:2612.15890) found this step and leaves the nature of the heavy companions open: neutron stars, heavy white dwarfs, or close pairs of ordinary white dwarfs.

The riddle is sharpest at 0.95 to 1.2 solar masses, too light for a normal neutron star. An [earlier result](https://flywheel.paradigma.inc/node/4c55ac28-57c3-43e6-b918-a554f863b75e) counted 89 companions there that are dark and have a mean eccentricity of 0.49, without an explanation. A dark object cannot tell what it is. We looked for one that still shines. The star found here belongs to this group: taken as dark, its companion has 1.08 solar masses.

## The system

Gaia DR4 312030271703261440 is a red dwarf of 0.42 solar masses, 165 parsecs away. The GAMS catalogue contains its orbit. We found no earlier claim about the star under any of its names as of 29 December 2026 (arXiv, Zenodo, Skydex, VizieR, Flywheel, web; SIMBAD was offline). Two related lists do not contain it: Flanagan, 15 December, 171 cool stars with the light of a white dwarf ([Zenodo](https://doi.org/10.5281/zenodo.25250427)), and Pieck, 28 December, a GALEX search of 10,417 orbits of the GAMS catalogue with 20 hot white dwarfs, the five heavy ones all on eccentric orbits ([Zenodo](https://doi.org/10.5281/zenodo.25700619)). A third, Cao et al., 26 December, reports six very heavy white dwarfs in Gaia orbits; its files are not public, so we cannot say if our star is among them ([Zenodo](https://doi.org/10.5281/zenodo.25666710)).

| | |
|---|---|
| Period | 2069 +- 52 days (DR4: 1995 +- 26) |
| Eccentricity | 0.50 +- 0.02 (DR4: 0.48) |
| Distance between the two stars | 3.8 au on average, 1.9 au at the closest |
| **Mass of the hidden star** | **1.28 solar masses if it is alone (95% range 1.25 to 1.32; 1.22 to 1.33 with all systematic tests)** |
| Mass from its light only | 1.17 (95% range 1.02 to 1.30 with cautious errors) |
| Its temperature | 24,000 K (22,000 to 29,000) |
| Time since it formed | about 0.5 billion years |

**A third star.** Gaia DR4 312030267408341504 stands 5.9 arcsec away at the same distance and with the same motion. It is a white dwarf too, already listed as WD J005347.57+294215.79 (Gentile Fusillo et al. 2021). It has 0.84 solar masses and 14,000 K, and is about 1000 au from the pair. Its public DESI spectrum shows broad hydrogen lines and gives a gravity of log g 8.30 +- 0.07 (about 0.8 solar masses) and 14,000 to 16,000 K, which confirms the result from its colours.

## How we know that it is one white dwarf

**It shines.** A red dwarf gives almost no light at 200 nm. Swift's telescope separates the two places in the sky. The red dwarf's place has 17.89 +- 0.03 mag, the hot white dwarf beside it only 18.38 +- 0.04. SDSS shows the same in the near ultraviolet: u - g is 0.8, where red dwarfs have about 2.6. A public LAMOST spectrum of 2011 shows it once more: a fifth to a third of the light at 470 nm is hot light that no single red dwarf of the same type has. The spectrum is too noisy to show the hydrogen lines of the hidden star.

**Its brightness weighs it.** Heavy white dwarfs are small. From the light and the distance alone, without the orbit, the mass is 1.17 (95% range 1.05 to 1.27 with the measured errors, 1.02 to 1.30 with cautious ones). The wide white dwarf is fitted at the same time and calibrates the ultraviolet.

**GALEX agrees.** GALEX blends the pair and the wide white dwarf into one source. We separated them in the raw images. In the far ultraviolet (150 nm) the red dwarf's place has 17.49 +- 0.06 mag, the wide white dwarf 18.27 +- 0.09. Before this measurement we had calculated what each case predicts for the red dwarf's place: 17.45 for one heavy white dwarf, 17.98 for two ordinary ones. The wide white dwarf is about 0.3 mag brighter than the fit expected.

**The orbit agrees.** The wobble gives 1.08 if the companion is dark. But it gives 7% of the light, and this makes the wobble look smaller. With that light one mass fits both: 13 measurements, chi2 about 5. The orbit comes from our own fit of the raw Gaia epochs. It predicts two visits of 2014, which Gaia's own orbit did not use, to 0.9 mas. Without an orbit they are 23 mas off.

**The hot star is the one that pulls.** Could the light come from a fourth star, close to a pair with a dark body? A second point of light with 7% of the brightness drags the centre that Gaia measures, and the drag changes with the direction of the scan. We put such a point into the raw data:

- If it stands still 90 mas (15 au) from the red dwarf, the orbit fit gets worse by chi2 45 or more, at 120 mas and beyond by more than 190. The raw Gaia images show no second point with 7% of the light from 120 mas to 600 mas either (4 sigma or better).
- A fourth star closer than about 13 au would break the inner orbit. Of 300 possible fourth stars on circular orbits of 13 to 60 au, 5% fit the data. All of them stand almost exactly in front of or behind the pair, within about 50 mas.
- In the Swift images the ultraviolet light sits on the red dwarf to about 0.25 arcsec, which is the accuracy of these images.

So a small window is left: a fourth star in line with the pair by chance.

**Not two similar white dwarfs.** A pair of equal white dwarfs is too large for its light. With the measured errors the difference in ln L is above 40. We repeated the test with cautious errors (0.06 to 0.15 mag, two to four times larger) and with the separated GALEX light: the difference is 19, and still 8 without any measurement in the u band. The age also speaks against two ordinary ones: the wide white dwarf formed about 0.44 billion years ago from a star that lived only a few hundred million years. White dwarfs of 0.6 solar masses need more than a billion years to appear.

**A small extra body is possible.** The hot star could have a companion of its own, close to it:

- A brown dwarf or a very faint red dwarf of up to 0.15 solar masses fits as well as one star alone. A red dwarf of 0.2 would be bright enough to notice (worse by 18 in ln L).
- A second, colder white dwarf would still glow, because the system is younger than 0.95 billion years. One of 0.6 solar masses or more does not fit (worse by 8 or more in ln L). One of 0.45 to 0.5 is disfavoured but not excluded (worse by 2 to 4).

In these cases the hot star still has about 1.15 to 1.3 solar masses. The limit on the colder white dwarf needs the age. If the pair and the wide white dwarf had not formed together, an old, cold one of 0.6 could hide there, and the hot star would have 1.0.

**Not a neutron star.** At this distance a neutron star of that temperature would be more than 10 magnitudes fainter. A neutron star of 1.17 solar masses or more hidden next to the hot white dwarf does not fit either (worse by 15 in ln L): the total mass would be too high for the orbit.

## Why it matters

- **One member of the unexplained group is now seen directly**, unless a fourth star stands in line by chance. The light comes from a heavy white dwarf, not from a neutron star or a pair of light white dwarfs.
- **An eccentric orbit and a mass near 1.3 do not prove a neutron star.** This companion has both, and it is a white dwarf. If it had cooled for a few billion years, no survey would see it, and it would look like the neutron star candidates of DR4. The candidates near 1.3 need a test like this one. Others have warned that heavy white dwarfs share this mass range (arXiv:2309.15905, 2612.15890), and one more case with ultraviolet light is known (see below).
- **No strong kick was needed.** Neutron stars can get eccentric orbits from the explosion that makes them. Here the wide white dwarf still belongs to the pair: they move by 0.76 km/s against each other on the sky (99% limit 1.1; 0.93 with the orbit of DR4), and 2.1 km/s would free it. The proper motions in the Gaia catalogues seem to say otherwise (7.6 km/s in DR3), but they come from fits without an orbit and contain the wobble: the same fits of the raw epochs give the same false values. A kick of tens of km/s would have broken this system.
- **Standard evolution does not predict this orbit.** The hidden star was once a giant larger than the present closest distance of 1.9 au. Friction should have shrunk the orbit and made it round. One possible cause of the eccentricity is the pull of the wide white dwarf: it can stretch the inner orbit within about 200 million years (order of magnitude), less than the time since the hidden star formed. We have not calculated this in detail. Another idea, named in the GAMS paper, is that the heavy star was made by the merger of an inner pair.
- **Dark masses can be too low.** Taken as dark, this companion has 1.08 solar masses. In truth it has 1.2 or more.

## The ages do not tell yet

The two white dwarfs formed together, so their ages should agree. If one star made the heavy one, they do agree within their errors. The heavy star looks younger by 0.03 to 0.22 billion years, with a probability of 60 to 99%. The result depends on the relation between the first and the final mass of a star (three published ones: [Cummings et al. 2018](https://arxiv.org/abs/1809.01673), [El-Badry et al. 2018](https://arxiv.org/abs/1805.05849), [Cunningham et al. 2024](https://arxiv.org/abs/2310.15410)) and on the models of the heavy star (three sets). This neither shows nor excludes that it was made by a merger of two stars. The system as a whole is 0.6 to 0.7 billion years old, and younger than 0.95 (95%).

## What was known before

- **A very similar case is already published.** [El-Badry et al. 2026](https://arxiv.org/abs/2608.06453) followed up Gaia DR3 2919995917769953408. A dark-looking companion of 1.31 +- 0.06 solar masses circles a K dwarf on an orbit of 457 days with eccentricity 0.82, and GALEX sees strong ultraviolet light. One white dwarf of 1.29 solar masses fits their data only poorly. They prefer two white dwarfs, 0.94 and 0.37. As in our system, the light asks for a lower mass than the orbit. Either both systems have a small extra body, or the models of heavy white dwarfs are slightly off.
- **White dwarfs with a Gaia orbit have been seen in ultraviolet light before.** [Garbutt et al. 2024](https://arxiv.org/abs/2403.07985) list 206 binaries with an ultraviolet excess and a Gaia orbit, mostly next to Sun-like stars and with ordinary masses. Their [2026 paper](https://arxiv.org/abs/2609.25216) adds 2,597 candidates. We could read only the example rows of their tables, not the full tables; the heaviest there has 1.11 +- 0.16 solar masses.
- **Heavy white dwarfs in binaries.** The companion of HR 8210 (IK Pegasi) has 1.08 to 1.24 solar masses and is seen in the far ultraviolet ([Vennes and Kawka 2008](https://arxiv.org/abs/0806.4742)), on an orbit of 22 days. Five companions near 1.2 with orbits of weeks are known only from their pull ([Yamaguchi et al. 2024](https://arxiv.org/abs/2309.15905)). In Gaia orbits near 1 au, massive white dwarfs are ten times rarer than among single stars ([Hallakoun et al. 2024](https://arxiv.org/abs/2311.17145)).
- **The same test on neutron star candidates.** Swift looked at four wide ones from Gaia DR3 and saw no ultraviolet excess ([Sbarufatti et al. 2024](https://arxiv.org/abs/2404.16170)). The authors of the GAMS catalogue have announced a test with GALEX.

So our star is not the first of its kind. New are this system, the second one that we knew of when this page was written on 24 December 2026 (Pieck listed five white dwarfs of 0.9 solar masses or more with ultraviolet light on eccentric orbits four days later); the proof that a companion from the group of 0.95 to 1.2 is a heavy white dwarf; and the wide third star, which gives the age and rules out a strong kick. Two equal white dwarfs are excluded here. A heavy one with a light, cold one, as preferred for the published system, is not fully excluded.

## What could still be wrong

- **The mass leans on models.** The main value uses models with a carbon and oxygen core (Bedard et al. 2020). A star this heavy may have an oxygen and neon core. Those models (Camisassa et al. 2019, Althaus et al. 2022, with general relativity, up to 1.369 solar masses) give 1.27 (1.23 to 1.30). The carbon and oxygen models of the same group give 1.27 (1.23 to 1.31). From the light alone both give 1.13 (1.05 to 1.25), so with them the light and the orbit agree less well: 2.5 errors instead of 1.8. Masses above 1.33 are allowed in these models but do not fit.
- **A fourth star** in line with the pair, as described above, is not excluded. Then the orbit would need a dark body of 1.08 and the hot star would be a separate one.
- **No velocity yet.** Gaia took 44 velocity spectra of the red dwarf, but they are too faint (signal to noise 0.65) to show the orbit.
- **The two weighings differ by about 2 errors** (1.17 +- 0.05 from the light; 1.39 +- 0.04 from the orbit with that light). They meet at 1.28 because a heavier star is fainter. A small extra body, as described above, would also explain the difference. A spectrum of the hidden star would remove this doubt.
- **The red dwarf's mass** comes from its infrared light (Mann et al. 2019). 5% more or less changes the result by 0.02 or less.
- **The period** is as long as Gaia's data. DR4 used about five years, our fit has two more visits from 2014. With DR4's orbit the mass is 1.27.
- **Flares.** A flare could brighten the red dwarf for minutes. But GALEX (2003), SDSS (2009), LAMOST (2011) and Swift (2013, 2014) agree with one constant star.
- **How it was found.** We looked at about 50 heavy companions of red dwarfs for blue light and for GALEX sources. This is the only one hotter than 20,000 K; a second one with weaker blue light is under study. Its GALEX source missed our frozen limit of 3 arcsec by 0.3, because GALEX blends the pair with the wide white dwarf. We noticed it after the test. So this is one proven case, not a statement on how many there are. The same holds for its wide third star: searches that ask for clean photometry or for no blue neighbour throw out such systems, so its presence says nothing about how often heavy companions have one.

## How to test it

A spectrum from 350 to 450 nm shows the broad hydrogen lines of the hidden star and gives its gravity. The gravitational redshift should be about 190 km/s for 1.28 solar masses, against about 30 for an ordinary white dwarf.

## Reproduce

`python verify.py` downloads the raw epochs, the Swift images, the catalogues and the cooling tables, and repeats every fit (about 20 minutes). The table `data/galex_split.csv` (the separated GALEX light) was made from the raw count images with `hw1galex.py`. The table `data/centre_pull.csv` (how a second point of light shifts the measured centre) was made from Gaia's raw image windows with the programs `hwfourth.py` and `hwtab.py` in `programs/planets/src` in our public repository. `figure.py` draws the figure.

Models: Bedard et al. 2020 and the Montreal group; La Plata group; spectra by Koester 2010. Swift zero points: Breeveld et al. 2011. Gravity and brightness of the wide white dwarf agree with Gentile Fusillo et al. 2021 (0.81 solar masses, 14,000 K).
