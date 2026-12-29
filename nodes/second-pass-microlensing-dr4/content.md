# Five more microlensing events missing from the Gaia DR4 event list, all confirmed from the ground; three were filed as young stars

When a star or a dark object passes almost in front of a more distant star, its gravity brightens that star and shifts its position by about a milliarcsecond. The Gaia team lists 1,360 such events in DR4 ([arXiv:2612.04044](https://arxiv.org/abs/2612.04044)).
In an earlier node we searched the raw Gaia positions of 77 million stars brighter than G = 16 and found seven events that are not on the list. That search missed most of the events it could have seen. This node reports a second, more tolerant pass over the
same stars.

It adds five bright events. **Two of them had been noticed as possible lensing before us.** [N. McDermott](https://doi.org/10.5281/zenodo.25217936) reported 2073925602873279616 as a probable event on 15 December 2026, with a tentative shift and no Einstein radius. [A. Roberts](https://doi.org/10.5281/zenodo.25137735) listed 4201161465044088576 on 12 December, as doubtful. This node, of 23 December, gives the first Einstein radius and lens mass for both. For the other three we found no earlier report as lensing, as of 29 December 2026.

For each of the five, a lens fitted to Gaia alone forecasts how much the star should have brightened, and when. Images from the ASAS-SN survey, which the fit did not use, show that brightening.

![Light curves and position shifts of the five stars](figure1.png)

*Left: brightness. The black line is a lens fitted to Gaia only; orange squares are ground-based data that the fit never saw (ASAS-SN, and ZTF for the fourth star). Right: shift of the star along Gaia's scan direction at each visit, with the lens model.*

## The five events

| Star (Gaia DR4) | G | Peak | Einstein radius (mas) | Lens mass (Sun = 1) | Ground-based brightening / forecast | Listed before as |
|---|---|---|---|---|---|---|
| 6094197820076279936 | 14.9 | 2015.8, 3.5 mag | 2.24 (2.05 to 2.44) | 0.75 (0.68 to 0.82) | 1.02 +/- 0.02 | young star, ASASSN-V J140509.49-475134.9; not as lensing |
| 2073925602873279616 | 14.5 | 2017.8, 0.8 mag | 1.29 (1.00 to 1.63) | 0.08 (0.06 to 0.11) | 0.99 +/- 0.03 | young star, ASASSN-V J200258.85+385539.0; **probable lensing (McDermott)** |
| 4201161465044088576 | 14.7 | 2017.8, 0.9 mag | 1.27 (0.99 to 1.62) | 0.21 (0.11 to 0.47) | 1.06 +/- 0.03 | young star, ASASSN-V J191306.32-092502.7; **doubtful lensing candidate (Roberts)** |
| 3080710501610459776 | 14.7 | 2018.7, 0.3 mag | 1.26 (1.05 to 1.47) | 0.40 (0.32 to 0.49) | 0.93 +/- 0.01 | nothing |
| 4050585104314985600 | 14.4 | 2018.1, 0.2 mag | 1.26 (1.15 to 1.36) | 0.88 (0.60 to 1.48) | 0.92 +/- 0.11 | nothing |

Einstein radii and masses come from a joint fit of Gaia's positions, Gaia's G light curve and the ground-based nights. Ranges are 68%.

- **Three of the five are in the variable star index as young stellar objects.** Automatic classification of ASAS-SN light curves gave them that label. A single smooth rise and fall, with a star that moves as a lens requires, is lensing. The ASAS-SN team
  [reported two events](https://arxiv.org/abs/1803.01001) of the same kind in its own data and expected more to be hidden there.
- **6094197820076279936 brightened 25 times** in October 2015, which made it a star of magnitude 11.4 for a few days. We found no earlier report of it as a lensing event. Four days after this node, [Hendrik](https://skydex.org/microlens-mass-asassn-v-j1405-hendrik) published an independent study: Einstein radius 2.19 +/- 0.19 mas and 0.72 to 0.77 solar masses, in agreement with ours, and a white dwarf as the probable lens.
- **2073925602873279616 has the lightest lens:** 0.08 solar masses, at the border between stars and brown dwarfs (95% range 0.04 to 0.14).

- **4201161465044088576 was measured again** by the [Peyton Survey](https://github.com/ogienet/peyton-survey/blob/main/data_release_1/tables/lens_masses.csv) (their star 5, public since 25 December): 0.96 (0.82 to 1.10) mas and 0.09 (0.06 to 0.12) solar masses. That is lower than our values in the table, and close to our fit without extra light (0.10, next table). The mass of this lens is therefore open within a factor of about two.

## How sure are the masses?

The mass depends on how much of the light belongs to the lensed star. Any extra light, from the lens or an unrelated star, makes the true event stronger and the mass higher. We fitted each event twice:

| Star | Mass, no extra light | Mass, extra light free | Extra light / star |
|---|---|---|---|
| 6094197820076279936 | 0.75 (0.68 to 0.82) | 0.78 (0.71 to 0.85) | 0.02 (0.00 to 0.18) |
| 2073925602873279616 | 0.03 (0.03 to 0.04) | 0.08 (0.06 to 0.11) | 1.02 (0.60 to 1.54) |
| 4201161465044088576 | 0.10 (0.07 to 0.16) | 0.21 (0.11 to 0.47) | 0.51 (0.19 to 0.91) |
| 3080710501610459776 | 0.40 (0.32 to 0.49) | 1.05 (0.54 to 1.84) | 1.16 (0.31 to 2.27) |
| 4050585104314985600 | 0.88 (0.60 to 1.48) | 1.61 (0.89 to 3.70) | 0.63 (0.13 to 1.84) |

The table of events quotes the fit without extra light for the first and the last two stars, and the free fit for the second and third, whose light curves ask for extra light. For the last two stars the data hardly constrain the extra light: the range in the last column mostly reflects the
allowed range of 0 to 3. An ordinary star of low mass explains each of the five lenses. None of them needs to be a dark remnant, though we did not measure the light of the lenses.

## The ground-based test

For each star the lens was fitted to Gaia alone and used to predict the brightness on every ASAS-SN and ZTF night. A result of 1 means the forecast is right, 0 means no brightening. The same fit on up to 10 nearby stars of similar brightness per series shows what chance can do.

- In the series that cover the event, no comparison star reaches the value of the target (0 of 7 or 8 in ASAS-SN V for each star; 0 of 8 in ASAS-SN g and 0 of 10 in ZTF g and r for 3080710501610459776).
- **The date is right.** Moving the forecast in time by up to two years either way, in steps of 0.1 year, the best shift is zero for all five.
- For 3080710501610459776 the measured brightening is 7% below the forecast, more than the error allows. Gaia did not observe the peak, so a forecast from Gaia alone has to extrapolate. The joint fit removes the difference with a slightly different path.

## How the second pass worked, and how many false alarms it has

The second pass is led by the light curve: a star must show one bump of lens shape in Gaia's G, and its position must follow the same lens. Its limits were fixed before the final step. 107 stars pass. The same search on light curves turned upside down, which no lens can produce, passes
68. **So the list as a whole is not clean, and a star on it is only a candidate.** Two further conditions, a lens-shaped light curve far better than a smooth curve and positions far better than a brightening neighbour, leave 30 stars against 2 upside-down ones. We chose these two
conditions after seeing the list.

This is why we report only stars that pass the ground-based test. The second pass recovers 16 of 39 strong events of the DR4 list in this magnitude range (41%), against 12% for the first. Other candidates have no useful ground-based data, or failed the test.

## What could still be wrong

- **One lens, one source.** Binary lenses or sources were not fitted. The fits describe the data well (position chi2 17 to 37 for 29 to 53 visits), so nothing asks for them.
- **An active star is excluded for four of the five** by the size and the single smooth shape of the bump, together with a position shift of the predicted form. The weakest case is 4050585104314985600, a red giant 0.2 mag brighter for half a year, in a crowded field near the
  Galactic bulge. Its positions decide: chi2 17 for the lens against 149 for a brightening neighbour, with 32 visits.
- **A neighbour's light** can enter ASAS-SN's large pixels. The fit includes the share of the light that belongs to the star, from Gaia's magnitudes of its neighbours.
- **Novelty.** The five are not in the DR3 or DR4 event tables, nor within 2 arcminutes of an alert by Gaia, OGLE, KMTNet, MOA or ASAS-SN, and we found no journal or arXiv paper that calls them lensing events. SIMBAD could not be queried.
  Correction of 29 December 2026: the first version had not searched Zenodo, Skydex and GitHub, and so missed McDermott and Roberts. We have now searched all three, by star number, survey name and position. The first three stars also stand as infrared brightenings of catalogued variables, not as lenses, in the [NEOWISE lists of A. Shortz](https://github.com/AlanShortz/oddsky) (30 October 2026). For 3080710501610459776 and 4050585104314985600 we found nothing.
- This is not a rate. Only events with ground-based confirmation are given.

## Checking the numbers

`verify.py` repeats the Gaia fits, the forecast against the ground-based data, the time shifts and the joint fits from the tables in `data/`, then downloads the epochs of the five stars from the Gaia archive and fits the Einstein radius again. It takes about 40 minutes on 3 cores.
`verify.py joint one 2073925602873279616` runs only the joint fit of one star. The counts of the second pass and its false alarms come from the search code and are not repeated there.

Data: ESA Gaia DR4 epoch astrometry and photometry. ASAS-SN Sky Patrol V3 ([Shappee et al. 2014](https://doi.org/10.1088/0004-637X/788/1/48), [Kochanek et al. 2017](https://doi.org/10.1088/1538-3873/aa80d9)). ZTF public data release light curves through the SNAD service. Variable star
index: AAVSO VSX.
