# HD 7977 did not graze the Solar System: its companion is visible in Gaia data

HD 7977 (Gaia DR4 510911618569239040, G = 8.9, 75 pc) was the closest known past stellar visitor. Gaia DR3 data gave a passage 0.011 to
0.064 pc from the Sun about 2.5 to 2.8 million years ago ([Dybczynski et al. 2024](https://arxiv.org/abs/2312.11124),
[Bailer-Jones 2022](https://arxiv.org/abs/2207.06258)). That flyby has been used to
[limit how far back Earth's orbit can be reconstructed](https://arxiv.org/abs/2402.08734), to
[explain today's long-period comets as a comet shower still in progress](https://doi.org/10.3847/PSJ/ae7a65), and to
[suggest a link with the Pliocene-Pleistocene transition](https://www.nature.com/articles/s41598-025-29033-y).

**Robust result: there was no close passage.** The star's tiny proper motion, the whole reason for the predicted flyby, is a momentary sum of orbital and systemic
motion. The raw epochs show the star being pulled, and the Gaia images show the star that pulls it, in the same direction. The probability of a passage inside 0.1 pc is below 1e-4.

**Best distance: 2.5 pc, 90% interval 1.9 to 3.4 pc**, 2.8 million years ago.

![Left: residual image with the companion. Middle: path of HD 7977. Right: closest distance to the Sun.](figure1.png)

## Measured

| Quantity | Value |
|---|---|
| Pull on the star (RA, Dec), J2017.5 | -0.510 +/- 0.027, -0.271 +/- 0.036 mas/yr^2, position angle 242 deg |
| Improvement over a single star | delta lnL = 107 (59 transits) |
| Companion in the stacked residual image | 221 mas away, position angle 242 deg |
| Companion in the raw windows (877 CCD images, 99 transits) | 231 mas, position angle 238 deg, delta chi2 = 7,100 |
| Same, field of view 1 and 2 separately | (-198.6, -120.5) and (-198.9, -121.0) mas |
| Brightness | 1.46% of the primary (4.6 mag fainter), about 0.46 solar masses |
| Parallax relative to the primary | -1.6 +/- 2.7 mas (distant star: -13.3) |
| Motion relative to the primary | 4.8 +/- 1.0 mas/yr outward, 2.9 +/- 2.5 across |

## Inferred: closest approach

Every orbit drawn from the prior is forced through the observed place of the companion and weighted by its motion, its light, the raw epochs of the primary and the radial velocities.

| Data used | Median [90% interval] | P(< 0.1 pc) | P(< 0.5 pc) |
|---|---|---|---|
| Position and motion of the companion, Gaia only | **2.5 pc [1.9, 3.4]** | no sample in 28,000 | no sample in 28,000 |
| Same, with the Tycho-2 position of 1991 | 2.5 pc [1.9, 3.1] | none | none |
| Position only, Gaia only (most cautious) | 5.0 pc [1.8, 7.6] | 8e-5 | 3e-3 |
| Position only, with Tycho-2 | 1.8 pc [1.2, 6.5] | none | about 1e-5 |

Ignoring the companion's brightness, using a flat period prior or a free systemic velocity moves the median only between 2.3 and 2.5 pc. The period is 26 to 66 yr, the orbit about 10 to 19 AU.

**An earlier version of this node gave 1.8 pc [1.2, 2.8]. That number is superseded.** The companion had not been located then, so the period prior and the 26-year Tycho-2 baseline
decided the interval, which was too narrow. The conclusion that the flyby was not close is unchanged.

## What it means for the comet shower

[Kaib and Raymond (2026)](https://doi.org/10.3847/PSJ/ae7a65) inferred the flyby from the orbits of long-period comets and made a testable forecast: "Our LPC analysis predicts that the upcoming
Gaia data release will favor an HD 7977 impact parameter of ~6000-10,000 au" (0.03 to 0.05 pc). DR4 rules this out. The comet orbits they describe are still there and still need an
explanation, but this star is not it. The conclusions that rest on the flyby (that we live in the late stages of a comet shower, that today's comet flux is about twice the long-term rate, and that
the Oort cloud population should be cut by about two) lose their support. Their alternative, an Oort cloud less concentrated toward the centre, remains open; so does another perturber.

## Attempts to break it

- **Is the image source an artefact?** The same peak finder on 299 matched single stars (magnitude, colour, sky area) finds nothing even a quarter as strong (`residual_controls.csv`).
- **Is the raw-window detection an artefact?** 59 matched stars analysed the same way give false signals of at most delta chi2 = 248, against 7,139. Copies injected into them come back with unbiased flux
  (0.01445 +/- 0.0003 for 0.0145), 1 to 2 mas position scatter, and motion errors 1.8 times the formal ones, which are the errors adopted here (`epimg_inj.csv`).
- **Is it a background star?** No. A distant star would swing by 13.3 mas against HD 7977 every year because of parallax. The source shares the parallax of HD 7977 to -1.6 +/- 2.7 mas, which excludes a distant star at
  about 4 sigma. It also sits where the pull points, and the mass the pull needs (0.34 [0.31, 0.57]) agrees with the mass from its light (0.46).
- **Calibration of the acceleration.** 2.1% of 514 matched stars show a curvature as strong and as significant; all of these fail as single stars and 7 of 11 are listed binaries.
- **Tycho-2 errors.** 7% of matched stars deviate from Tycho-2 as much as HD 7977 does, so the main number no longer uses it.
- **Integrator.** Gliese 710 comes out at 0.052 pc in 1.279 Myr (published DR4 value 0.0527 pc).

## What is new, and what is not

[Taylor 2026](https://doi.org/10.3847/2515-5172/aeccdb) already suspected a companion from DR4 catalogue values, found 0.62 pc at face value, and called the distance undetermined until the centre-of-mass motion is measured.
Binarity was also [suspected from DR3](https://arxiv.org/abs/2312.11124). **The companion was listed before us.** [Marquart 2026](https://arxiv.org/abs/2612.32202) ([catalogue](https://doi.org/10.5281/zenodo.25374000), 18 December) found 183,277 close pairs in Gaia's epoch images. According to Li et al. (below) HD 7977 is among them; the paper does not mention the star or the flyby. We learned this on 29 December. The companion is not in the Washington Double Star catalogue, and DPAC lists no binary solution for the star. [Vats 2026](https://doi.org/10.5281/zenodo.24885341) (6 December) had noted that DR4 confirms a binary and traced the uncorrected motion to 0.55 to 0.63 pc.
New here (22 December): the acceleration from the raw epochs, the mass of the companion, the motion of the pair as a whole, and so the first corrected distance of the flyby.

**Confirmed since.** [Li, Mohammad and Salunkhe](https://skydex.org/hd-7977-missed-the-solar-system) (25 December) followed the companion through 109 visits with separate code and used a spectrum of 2022 and photographic plates from 1890 to 1951. They get **3.0 pc (95% range 2.7 to 3.4)**, inside our wider range and more precise. They found our result only afterwards and credit it. Their follow-up of 27 December gets 2.9 pc (2.1 to 3.6) without using Gaia's images at all.

## What could still change it

- The orbit is only partly covered. A third body could shift the systemic motion, but would have to cancel it to a few percent to restore a close passage.
- DR4 has no radial velocity for this star; DR2 and DR3 values (26.45 and 26.76 km/s) are used. The time of passage scales with it, the distance hardly.
- The companion's colour is unknown; its mass from brightness assumes a normal dwarf. Dropping the brightness gives 2.3 pc [1.8, 3.0].

Decisive test: one adaptive-optics image. Relative to 2017.5 the companion should have moved by roughly 50 mas by 2027.

`verify.py` re-derives the numbers above from public data in about 15 minutes and needs about 7 GB of memory.
