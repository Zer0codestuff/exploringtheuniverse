# One Gaia DR4 black hole lens survives light from an unseen companion; the 8.5 solar mass candidate does not need a black hole

A dark object passing in front of a star brightens it and shifts its position. The shift gives the Einstein radius, and with the parallax effect in the
light curve it gives the lens mass. The [first Gaia DR4 study of dark lenses](https://arxiv.org/abs/2612.06217) used this on 28 events and reported one certain
isolated black hole, ULENS-0826, plus three "silver" black hole candidates: ULENS-0521, 0323 and 0648.

That study allowed extra light only from the lens itself. In crowded fields a more ordinary case is common: another star, too close for Gaia to resolve,
shares the light. When the source brightens, the combined image moves toward it and back. That mimics the shift caused by a heavy lens.

**The two main results below were published by others before us.** [R. Kadlec](https://doi.org/10.5281/zenodo.24964774) (Zenodo, 8 December 2026) found that a blended companion explains ULENS-0521 far better than a lens, with a lens mass below about 3.2 to 3.6, and that ULENS-0826 survives. [V. Mathur](https://doi.org/10.5281/zenodo.25104126) (11 December) tested all events of the DR4 list and found the same for both.
[pharaouk](https://skydex.org/gaia-dr4-microlensing-bh-vim-harmonic-audit) (Skydex, 19 December) reached it again with the same kind of fixed companion as ours. We did not know this work when we published on 22 December, so ours is an independent confirmation. [E. James](https://doi.org/10.5281/zenodo.24812458) (4 December) had also recovered the shift of ULENS-0826, but called a mass above 3 not established. What we add is the full refit of all 28 events
with this option, with errors shared between neighbouring scans, and a lens mass for 0521 with the companion included.

![Left: lens masses under two assumptions. Right: how often chance favours a companion.](figure1.png)

## Result

| Lens mass, solar masses | Published | Source alone | With an unseen companion | P(M > 3) with companion | ln Bayes factor for a companion |
|---|---|---|---|---|---|
| **ULENS-0826** | 5.4 (+0.8, -0.7) | 5.1 (+0.8, -0.7) | **4.9 (+0.8, -0.6)** | 0.99 | 1 to 2 |
| **ULENS-0521** | 8.5 (+10.3, -2.9) | 2.4 (+0.6, -0.5) | **1.2 (+0.9, -0.5)** | 0.01 to 0.10 | 21 |
| ULENS-0323 | 12.6 (+8.4, -4.0) | 6.5 (+8.2, -3.8) | 0.5 (+1.3, -0.4) | 0.09 | 6 |
| ULENS-0648 | 13.1 (+23.6, -8.1) | 4.2 (+4.8, -2.5) | 3.4 (+4.8, -2.1) | 0.56 | 1 |

- **ULENS-0826 stays a black hole when an unseen companion is allowed.** None is needed, and allowing one leaves the mass unchanged. Moving companions and binary lenses were not tested.
- **ULENS-0521 needs a companion, not a black hole.** The companion improves the fit by 38 in -2 ln L; in 1,000 simulated events without one, the largest gain was 28. With the companion, the
  lens-induced shift is no longer significant (2 ln likelihood ratio 5).
- **ULENS-0323 is ambiguous.** Light from a companion or from the lens itself is preferred over a dark lens with a clean source (chance 2.4%).
- **ULENS-0648** has too few scans (31 visits) to separate the options.

## What rests on which data

- **Gaia alone:** every number for 0826, 0323 and 0648. For 0521, Gaia alone already gives a ln Bayes factor of 20.
- **OGLE:** 184 I-band points from the public [OGLE Galactic plane catalogue](https://arxiv.org/abs/2004.07289) are added for 0521 only. They confirm the light curve and parallax
  but do not drive the result.
- **Not used:** light curves from the OGLE Early Warning System. [Its terms](https://ogle.astrouw.edu.pl/ogle4/ews/ews.html) require permission before publication. KMTNet data are
  [free to publish after the proprietary period](https://kmtnet.kasi.re.kr/ulens/), but none covers these four events.

## All 28 candidates

We call a shift secure if 2 ln likelihood ratio exceeds 9 both with and without a companion, and is more than 1.5 times the largest value found when the same light curve is moved by whole
years against the astrometry (4 or 5 trials per event, which bounds chance only at the 20% level for any single event). **Seven of 28 pass:** 0826 (lens name
Izanamisia), Moirysia, Arawnisia, Balorysia, Duatysia, Yamisia and Acherysia (0648). Niflysia fails its own null (15 against 13). Secure means that the
shift is real, not that the mass is: for Moirysia and Arawnisia the mass changes by 1.3 to 2.4 times with the assumed blend, and Gaia measured Balorysia inside another star's window.
Values are in `table28.csv`. They are best fits to the Gaia data alone, not the medians of the table above. This is why 0521 has a gain of 33 there and 38 here (where OGLE is added), and why the masses of 0648 (33 and 97) are far above the medians (4.2 and 3.4): its measured parallax is consistent with zero, so its best-fit mass has no upper limit.

## Why the numbers differ from the published ones

1. **Neighbouring scans share errors.** Successive transits of these faint, crowded sources deviate together, by up to 0.8 mas. We merge each visit and fit a common error per visit.
2. **Parallax branch.** For 0521 the light curve allows two solutions: parallax 0.06 with the lens passing on one side, 0.14 on the other. The published 0.043 +/- 0.02 sits on the first. In our
   fits without a companion the astrometry prefers the second by 31 in -2 ln L. This alone lowers the mass from 8.5 to 2.4.

## What could still change this

- We assume the companion does not move relative to the source during the event. A moving companion or a binary source adds freedom, which weakens the black hole case for 0521 further but could also
  widen the error for 0826.
- The companion's position has a normal prior of 200 mas. Narrower priors raise the Bayes factor for 0521.
- Interferometry or adaptive optics could look for the companion of 0521: either a star of similar brightness 5 to 10 mas away, or one about 4 magnitudes fainter within 0.4 arcsec.
- We do not show that 0521 is not a black hole, only that the data do not require one: P(M > 5) is below 1%.

`verify.py` repeats the key fits with a separate code from the tables in `data/` (7 minutes; `--boot 200` adds the simulations). It gives 1.1 (+0.5, -0.4) or less for 0521 because it finds mostly one
of the two parallax branches, hence the range 0.01 to 0.10 above. Its own 200 simulations never reach the observed gain, though one comes close (36 against 40). Correction of 29 December 2026: the first version said that we found no published test of these candidates against an offset companion. That was wrong: we had not searched Zenodo and Skydex. The three earlier tests are named at the top.
