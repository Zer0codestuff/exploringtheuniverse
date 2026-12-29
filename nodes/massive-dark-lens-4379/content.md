# A dark lens above 1.5 solar masses, off the Galactic plane: a black hole or a neutron star

In September 2017 something dark and heavy passed in front of a faint blue star, Gaia DR4 4379409552792501376 (G = 15.5, RA 253.6453, Dec -1.2284, 25 degrees above the Galactic plane). Its gravity brightened the star by a third of a magnitude and moved it on the sky by up to one milliarcsecond. **J. J. Kim was the first to report the event**, [on Zenodo on 13 December 2026](https://doi.org/10.5281/zenodo.25168535), as a probable lensing event seen in the light of Gaia and ATLAS. We came to it independently, through the raw Gaia DR4 positions, and published on 22 December the first measurement of its Einstein radius and mass. Two later studies agree on the radius (see "Others who measured it").

![Brightening, shift, mass and light test](figure1.png)

## What is shown

- **It is a lens.** The star's positions fit a lens (chi-square 28 for 34 visits) and not a star alone (1451) or a neighbour that brightened (915). Positions alone put the closest approach at 2017.709. Brightness alone gives 2017.717.
- **Ground telescopes saw it too.** ASAS-SN measured 1.06 +/- 0.04 times the brightening forecast from Gaia, on the right date. One SkyMapper image in z shows 330 millimagnitudes (forecast 321). NEOWISE, at 3.4 micrometres, shows 243 (forecast 279). A lens acts on all colours alike.
- **It is dark.** Normal stars with the lens's mass and distance would outshine or redden the star. We tested one, two and three of them against 12 bands from the ultraviolet to 4.6 micrometres. Even the most favourable 1% of cases, weighted by the Galactic model, fit worse by 255 or more in chi-square. We split the mass equally, which is the faintest way to share it.
- **It is heavier than a white dwarf can be.** The Einstein radius is 2.91 +/- 0.08 milliarcseconds, large for any lens. The mass then follows from how much the Earth's motion bent the event. We see almost no such bend, so we get a lower limit and a loose upper one:

| Assumption about the unknown bend | Mass (Sun = 1) | 95% range |
|---|---|---|
| All sizes equally likely | 4.5 (2.7 to 11.7) | 1.9 to 56 |
| All vectors equally likely | 3.3 (2.3 to 5.6) | 1.7 to 13 |
| Our model of the Galaxy | 5.4 (2.0 to 6.5) | 1.5 to 8.9 |

Under all three, the chance of a mass below 1.4 is 1% or less. These ranges assume that the star itself is steady; see the drift test below.

## Others who measured it

| Study | Einstein radius (mas) | Mass (Sun = 1) |
|---|---|---|
| This node, 22 December 2026 | 2.91 +/- 0.08 | above 1.5 with 97% confidence; best values 3.3 to 5.4 |
| [Peyton Survey, 24 December](https://skydex.org/peyton-survey-1-gaia-stars) | 2.89 (2.77 to 3.01) | 2.0 (1.5 to 3.1), at least 0.8 of it dark; without ZTF 3.0 (2.0 to 5.3) |
| [J. J. Kim, version 1.3, 26 December](https://doi.org/10.5281/zenodo.25662480), with ATLAS | 2.90 +/- 0.10 | probably above 1.3 |

All three use the same Gaia positions, so the agreement tests the codes and not the data. The best mass depends on the light curves used and on what one assumes about the bend; the lower limits are close to each other. The Peyton value of 2.0 fits a neutron star better than our best values do. Kim gives a chance of 0.4 to 5% for a mass below 1.4, and 14% in the most pessimistic fit.

## What is not shown

**We do not know what it is.** With assumed numbers and motions of dead stars in the Galaxy we get: black hole 0.68, neutron star 0.30, pair of white dwarfs 0.02. If black holes are three times rarer than we assumed, the odds are 0.42 against 0.55. If they are three times more common, 0.87 against 0.13. These odds also rest on two choices: our black holes start at 5 solar masses, and one neutron star in five is drawn near 1.8.

A neutron star of 2 solar masses fits worse by only 3.8 in chi-square, so a heavy one is quite possible.

## Tests that could have killed it

- **A lighter lens in disguise.** We put lighter lenses into the data with the real scatter, 400 of each, and counted how often the fit makes them as heavy as this one. A second set of simulations, with a separate model and 120 lenses of each mass, gives higher rates. We trust the higher ones.

  | True mass | First set | Second set |
  |---|---|---|
  | 1.3 | 0 of 400 | not run |
  | 1.5 | 1 of 400 | 4 of 120 |
  | 2.0 | 13 of 400 | 12 of 120 |
  | 2.3 | 26 of 400 | 19 of 120 |

  So the mass is above 1.5 with about 97% confidence, and a neutron star is far from excluded.
- **A star that slowly drifts in brightness.** A drift could hide part of the bend. In 29 stars of like colour and brightness Gaia's G drifts by about 2 millimagnitudes in five years. Allowing that, 1.5 solar masses fits worse by 7.0 instead of 9.9. With any smooth (cubic) drift it is still worse by 5.4, but 2.0 solar masses by only 1.4. The star itself looks steady: its yearly ZTF levels from 2019 to 2025 stay within 5 millimagnitudes in g and 2 in r.
- **One bad visit.** Leaving out each Gaia visit near the event in turn, 1.5 solar masses still fits worse by 6.8 to 11.0.
- **Two independent halves.** Positions and brightness disfavour 1.5 solar masses by almost the same amount (4.9 and 5.1).
- **Error bars matter.** We scaled Gaia's errors to the observed scatter, and decided this before seeing its effect. With our earlier, larger errors the mass falls to 2.5 (1.7 to 4.5) for equally likely vectors, and the chance of less than 1.4 rises to 5%.
- **The fading of 2018** in ZTF is 1.37 +/- 0.24 times the forecast. Comparison stars scatter by 0.55, so ZTF adds little.

## How many such lenses should there be?

We searched the epochs of about 77 million stars brighter than G = 16 and wrote down a rule for heavy lenses before we looked at the final list. We already knew this star then, so its passing the rule is not a surprise. The count of others is a fair test.

- **Expected:** we put black hole lenses from our model of the Galaxy into the search. With 100 million black holes in the Milky Way, 1.9 +/- 0.3 should pass. None of the 200 simulated events of each other kind (neutron stars, white dwarfs, ordinary stars) passed.
- **Found:** three stars pass. One is this star. Another (5849637056532627712) is probably an active star, and the third (185957450966001920) has an ordinary DR4 orbit and no support from ZTF.
- **False alarms:** we ran the same search on light curves reflected in time, where no lens can be. One star passes. So the rule alone proves nothing: this star stands on the tests above.

One lens where 1.9 are expected means 0.5 (0.1 to 1.7) times the assumed number of black holes, if this one is a black hole. That agrees with 100 million, but also with a third of it. The range is counting noise only.

## How to settle it

The lens is now well clear of the star. A deep, sharp infrared or optical image should show nothing at the place below for a black hole or neutron star.

| Date | Separation (milliarcseconds) | Position angle, lens from star (degrees) |
|---|---|---|
| 2026.5 | 124 (120 to 129) | 16 (14 to 18) |
| 2027.5 | 138 (133 to 143) | 16 (14 to 18) |
| 2028.5 | 152 (147 to 158) | 16 (14 to 18) |
| 2029.5 | 167 (161 to 173) | 16 (14 to 18) |
| 2030.5 | 181 (174 to 187) | 16 (14 to 18) |

An image cannot tell a black hole from a neutron star. For that, someone needs unused photometry from 2017 that pins down the shape of the light curve. ATLAS observed this part of the sky then; its forced photometry needs an account, which we did not use. Kim has since used it (see the table above): the mass keeps a lower limit and almost no upper one.

**Earlier reports, as of 29 December 2026.** The first version of this text said that we found no earlier report. That was wrong: we had not searched Zenodo, where Kim listed the event nine days before us. We have now searched Skydex, Zenodo (descriptions of all its December 2026 records on these topics, and the files of about 120 of them), and public GitHub code, by star number and position. The studies in the table above are all we found that treat the star as a lens. The Peyton Survey adds that a search for unseen companions by B. Jordan (Skydex, 22 December) had tested this star and rejected its orbit fit.

**Searched without a match:** event lists (Gaia DR4, Gaia Alerts, OGLE, KMTNet, MOA, ASAS-SN, VSX); X-ray catalogues (ROSAT, 4XMM, Chandra, Swift); radio (NVSS, RACS, TGSS); radio pulsars within 20 arcminutes; images in the Hubble, ESO and Keck NIRC2 archives. We could not search Gemini, VLASS or Fermi. OGLE and KMTNet do not cover this position, and most of these X-ray catalogues cover only part of the sky, so a missing match there means little.

## How to check

`verify.py` downloads the Gaia and ZTF data and recomputes every number above except the "earlier, larger errors" line, the second set of simulations, the search counts and the archive searches (about 35 minutes). `injection.py` runs the disguise and drift tests. ASAS-SN limits daily requests, so its nightly table is in `data/`, as are the SkyMapper and NEOWISE visits.

**The model of the Galaxy.** Local numbers per cubic parsec: white dwarfs 0.0047, close pairs of them 0.00028, neutron stars 0.001, black holes 0.00017. Spread of velocities: 38, 38, 200 and 60 km/s. Black hole masses run from 5 to 40 with a slope of -2.3; neutron stars are 80% near 1.35 and 20% near 1.8, up to 2.3.

**Data:** ESA Gaia DR4; ASAS-SN Sky Patrol V3 (Shappee et al. 2014; Kochanek et al. 2017); ZTF through SNAD; SkyMapper DR4; NEOWISE, AllWISE and 2MASS through IRSA; Pan-STARRS DR2. **Models:** Castelli and Kurucz 2004; Pecaut and Mamajek main sequence. **Context:** the DR4 event list ([arXiv:2612.04044](https://arxiv.org/abs/2612.04044)) and its black hole follow-up ([arXiv:2612.06217](https://arxiv.org/abs/2612.06217)).
