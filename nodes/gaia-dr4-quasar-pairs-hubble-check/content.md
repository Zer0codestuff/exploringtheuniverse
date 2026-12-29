# Two quasars that Gaia's raw images split in two, checked with Hubble and radio telescopes

When two galaxies merge, their central black holes should spend a long time less than a few thousand light years apart. Hardly any such pairs are known at large distances, because at z = 2 they look like one star to nearly every telescope. Gaia's catalogue lists most of the closest ones as one source, but its raw images, first released with DR4, are sharp enough to split them.

We fitted these raw images for quasars with an odd shape in the catalogue and found two points in several of them. This node tests the method on independent data and reports two pairs.

- **SDSS J160037.58+344823.2** (z = 1.76): two points 0.069 arcsec apart, one source in the DR4 catalogue. Not an ordinary foreground star. Either two quasars 0.6 kpc apart, or one quasar behind a small lens nobody has seen.
- **SDSS J011114.41+171328.6** (z = 2.19): two points 0.217 arcsec apart, listed as two sources in DR4. **Not a lens.** Most likely two quasars 1.8 kpc apart, one bright in the radio and one silent.

Distances are projected on the sky; the true ones are larger.

![Hubble images, comparison of Gaia and Hubble, light curves](figure1.png)

*Top: Hubble images of both pairs. Bottom left: how strongly two points beat one point, in Gaia and in Hubble, for each target. Bottom right: brightness of the two points of J0111+1713 in Gaia's images.*

## Does Gaia see real pairs?

The Hubble snapshot programme 17455, "A Snapshot Survey of Sub-arcsec Dual Quasars and Lenses at z>2", photographed 144 quasars. We thank its team: the images, the target list and the discovery potential in them are theirs. We fitted all 144 with point-spread functions built from the same images. For 135 of them Gaia epoch images could be fitted too.

| Target | Gaia, 2014 to 2020 | Hubble, 2024 to 2025 | Share of B in F475W, F625W | Sources in DR4 |
|---|---|---|---|---|
| J1600+3448 | 70.1 mas, 333.0 deg | 68.6 mas, 335.1 deg | 0.33, 0.33 | 1 |
| J0111+1713 | 218.7 mas, 260.5 deg | 216.6 mas, 260.1 deg | 0.17, 0.17 | 2 |
| J0937+3550 | 221.7 mas, 94.3 deg | 222.7 mas, 94.1 deg | 0.50, 0.44 | 0 (*) |
| J0032+1624 | 256.5 mas, 314.5 deg | 256.9 mas, 314.3 deg | 0.40, 0.47 | 2 |
| J1718+3818 | 321.3 mas, 254.3 deg | 319.8 mas, 254.3 deg | 0.08, 0.07 | 2 |

(*) J0937+3550 is missing from the main table `gaia_source` and appears only in `all_source_astrometry`, as one source. Gaia's catalogue flags the brightness and position of the second source of J0111+1713 as unreliable and gives it no colours.

- **No false pair.** Hubble shows no pair within 0.45 arcsec in 123 targets. Gaia's rules flag none of them, which puts the false alarm rate below 2.4% (95%).
- **Three more pairs are found by both** (J0753+4247, J2221-0726, J2309+0027), but the second point has moved between Gaia and Hubble. In the first two it is also more than one magnitude redder. These are foreground stars, or in the case of J2309+0027 perhaps one.
- **Three real pairs are missed by the rules**: J0131+1303 and J0748+1910, because the fit is slightly worse than the rule allows, and J0224+0149, which is wider than the search. J0818+0601, a quasar already known as a wide lens, is fitted badly by both telescopes and is counted as unclear.

Only J1600+3448 is closer than 0.2 arcsec, so this test says little about how many such close pairs Gaia misses.

Euclid's first data release adds two objects in that range, both probably double stars by colour. Gaia gives 127 mas at 195 deg and 136 mas at 121 deg. Euclid's images, fitted freely with star images from the same fields, show the same directions within 13 and 2 deg, with smaller separations (100 and 93 mas) and larger shares of the second point. At this distance, close to one Euclid pixel, separation and share cannot be told apart well.

**What was fixed before the Hubble images were opened:** the Gaia fits of J1600+3448 and J0111+1713 and the rules for gain, blur and fit quality. Two rules were added later, a share above 0.03 and a separation below 0.45 arcsec. They matter for one target, J0041-0203, which has a neighbour at about 0.5 arcsec, at the edge of our fit.

## J0111+1713: a radio quasar with a silent companion

1. **Only A has a radio core.** The Radio Fundamental Catalogue gives a position from intercontinental radio interferometry. It agrees with Gaia's point A to 0.5 and 0.3 mas, and is 219 mas from B. In the public VLBA data of May 2016 the core has 46 mJy at 4.3 GHz and 40 mJy at 7.6 GHz. At the place of B there is nothing: less than 1.5% and 2.5% of A (95%, tested with artificial cores put into the data).
2. **So it is not a lens.** A lens magnifies radio and optical light of the same source alike. B has 0.21 times the light of A in Hubble's images and should show a core of about 10 mJy.
3. **A and B vary separately.** From 2015 to 2018 A faded by about half; B stayed the same within about 10%. Constant pairs of the same shape, put into the images of eight ordinary quasars, never gave anything similar.
4. **An ordinary star is excluded, a very metal-poor one is not.** The colours of B (F475W minus F625W = 0.65) and its steady light would fit a G or K star. We looked for the light of such a star in two spectra of the blend, from BOSS (2011) and DESI. Both show a bump at +375 km/s. It comes from below 4700 A, where the quasar has its own O I, Si II and C II lines, and would need a star 1.4 to 1.9 times as bright as B (DESI). Above 4700 A there is no such star: DESI gives 0.35 +/- 0.26 (G) and 0.40 +/- 0.21 (K) of B's light, BOSS -0.20 +/- 0.26 and 0.26 +/- 0.23. We gave a star of B's brightness to 659 other quasars of the same redshift. At any velocity from -600 to +600 km/s, the better of the two spectra would miss it in at most 2.4% of cases (G) or 0.9% (K). DESI alone is weakest at +200 to +225 km/s: 8.8% (G) and 5.8% (K). B also moves by only 0.4 +/- 0.2 mas per year relative to the quasar. About 0.3 chance stars of this colour and brightness are expected so close to any of the 174,679 quasars we started from, 0.02 with so small a motion.

## J1600+3448: the closest pair, still with two explanations

- **Not an ordinary star.** The DESI spectrum excludes a G or K star of B's brightness at any velocity between -600 and +600 km/s (less than about 0.7 of B at the least favourable velocity, 95%). B has the same colour as A within 0.07 mag, and the pair kept its place from 2017 to 2024.
- **Two quasars?** The distance would be 0.59 kpc. In [a recent study of dual quasars](https://arxiv.org/abs/2510.09059) the closest confirmed pair beyond z = 1 that we found named is 3.2 kpc apart. In the infrared the host galaxy has a neighbour 1.3 arcsec away and a curved band of light on the other side, which looks like a merger.
- **Or a lens?** The equal colours are what a lens predicts. The neighbour galaxy cannot be the lens: models with it need a third image that is not there. But a dwarf-sized galaxy in front, with an Einstein radius of only 0.034 arcsec, would be invisible in all existing images. We see no way to exclude it now. Our own estimate is that a few lenses this small exist among the quasars we searched, so this is not far-fetched.
- **No help from light curves or radio.** At 70 mas Gaia cannot measure the two points separately well enough. The object is faint in the radio (1.06 +/- 0.08 mJy at 144 MHz in LoTSS; nothing in five epochs of VLASS), so VLBI is not possible.

**What would decide:** spectra of A and B taken separately, with Hubble's STIS or adaptive optics. Two quasars differ in their emission lines; two images of one quasar do not.

## Limits

- **B of J0111+1713 has no spectrum of its own.** "Second quasar" is what remains when lens and star are excluded or unlikely. The blended spectrum shows only one redshift.
- **The star test was sharpened after a first look.** We chose the cut at 4700 A after seeing which parts of the spectrum made the bump. Without the cut, 26% of the starless DESI quasars show as strong a bump somewhere between -600 and +600 km/s, so it was never significant, but a star at +375 km/s could not have been excluded either.
- **Stars with very few metals have weak lines.** With model spectra (5000 K) the BOSS spectrum would miss a star with a tenth of the Sun's metals in up to 4% of cases, one with 3% in up to 14%, and one with 1% in up to 35%; the DESI spectrum in up to 9%, 23% and 46%. The star test of J1600+3448 used ordinary stars too, but there the equal colours of A and B also speak against a star.
- **Infrared statements** (host, neighbour, curved band, lens models), the radio fluxes from LoTSS and VLASS, the count of chance stars, the test with metal-poor stars, the artificial pairs and the Euclid fits come from our own analysis and are not repeated by `verify.py`.
- **Prior work.** DR4 itself lists point B of J0111+1713 as source 2784185886475192195 (G = 21.05, 216 mas at 261 deg). Gaia's own [catalogue of sources around quasars](https://arxiv.org/abs/2612.05683) searches for lensed quasars; it has one component for each of our two. New here are the check with Hubble, the radio test, the star test and the light curves of the two points. J1600+3448 and J0111+1713 are not in ten papers on dual and lensed quasars that we searched by name, and web searches for the names find nothing. The team of programme 17455 may have both in preparation. A [public archive of 2026-12-23](https://doi.org/10.5281/zenodo.25561439) (not peer reviewed) fits Hubble images of six other quasar pairs, among them images of programme 17455; its description names neither of our two, and neither does the first version of that archive ([8 December](https://doi.org/10.5281/zenodo.24964774)), which studies six other pairs. On 29 December 2026 we searched Skydex, Zenodo (descriptions of all its December 2026 records on these topics, and the files of about 120 of them), and public GitHub code, by name, Gaia number and position: no report of either pair. SIMBAD did not answer. J0111+1713 is a known flat-spectrum radio source (CLASS, 39 mJy at 8.4 GHz, one component).

## Data

Gaia DR4 epoch images (DataLink); [HST programme 17455](https://www.stsci.edu/hst-program-info/program/?program=17455) (MAST); [Astrogeo VLBI images](https://astrogeo.org/images/J0111+1713/) of the VLBA programme BP192 and the [Radio Fundamental Catalogue](https://doi.org/10.3847/1538-4365/ad8c36) (Petrov and Kovalev 2025); DESI DR1; SDSS/BOSS (plate 5139); LoTSS; VLASS; Euclid DR1 (IRSA). `verify.py` downloads the data and repeats the fits; `data/hubble_gaia_table.csv` lists all 144 targets.
