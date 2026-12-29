# An unknown near-Earth asteroid, about 100 m in size, passed the Earth at 9 lunar distances in April 2019 and nobody noticed

**In short.** Gaia DR4 lists about 2,000 Solar System sources that its team could not identify. One of them, source -4157684062, was seen three times within six hours on 3 April 2019. We found the same body in TESS images over 16 days, in three SkyMapper images and, faintly, in ZTF images one month later. One orbit fits all four telescopes. It belongs to no designated object. The asteroid passed the Earth on 26 April 2019 at 0.0238 au (9.3 lunar distances) and comes back in spring 2035. **It is no danger**: none of 300 possible orbits comes closer than 0.0139 au (5.4 lunar distances) until 2126.

We have not reported it to the Minor Planet Center. It has no designation. The values are unofficial.

![Figure 1](figure1.png)

*Figure 1. Top: TESS images added along the orbit. The body was first found on 3 to 5 April. The orbit then predicted the two later places, where it was found again. Middle: the same path run 6 hours early or late, where nothing may be seen. Bottom: SkyMapper (red: place of the orbit; blue: where it is in the other image, empty here) and ZTF.*

## How it was found

1. **Gaia.** Three transits (00:20 to 06:21 UT), 23 CCD positions, G = 20.05, 67 arcsec per hour, at Dec -52, 6 degrees from the Galactic plane. Six hours fix the motion but not the distance: 220,761 orbits on a fine grid agree with Gaia, from 0.017 to 0.24 au. All are near-Earth orbits.
2. **TESS.** We added up the full frame images of 3 to 6 April (sector 10, camera 2) along each of these orbits. The brightness (T = 19.0 to 19.8) was written down before. One narrow peak stands out: signal to noise 9.5 at 0.110 au.
3. **Predictions.** The orbit from Gaia and the first two days of TESS gave the place on another detector for 7 to 8 April, then for 12 to 15 April. The body was there both times, within 1.4 and 0.7 pixels (21 arcsec each).
4. **SkyMapper.** The orbit from Gaia and TESS gave the place for 8 April with an error of 1.3 arcsec. This was written down before any image was opened. The g, r and i images show the body 1.7 arcsec from there, at G = 19.3 as predicted.
5. **ZTF.** The body is there on 2 to 5 May, 0.8 sigma from the predicted place, but 2.5 mag fainter than the usual brightness law says. Our first search asked for the predicted brightness and failed.

## How sure is it

| Test | Real | Null |
|---|---|---|
| TESS blind search, all 220,761 orbits | S/N 9.5 | 37 full searches (24 with the family of orbits moved on the sky, 6 with the images shifted by hours, 7 with images 3.4 days earlier): highest 5.4 |
| TESS, 31 March to 15 April, at the places of the orbit | four periods, S/N 6.5 to 12.8 each | 80 places around: highest 2.3; same path 2 to 12 hours early or late: highest 0.6 |
| SkyMapper, fitted together with all Gaia stars nearby | g 12.4, r 19.5, i 10.7 | five other i nights, best place within 6 arcsec: highest 3.7 |
| ZTF, six images, search over the error of the orbit | S/N 9.7, or 7.0 without the best image | 1,000 searches with every image moved on its own, without the best image: highest 5.3 |

37 null searches alone only say that a false alarm is rarer than about 3 percent. The strength is in the predictions: later places, brightness and trail length all came out right, with three other cameras than Gaia's.

**Control.** The known near-Earth asteroid 2008 HS3 was near the same field, at similar speed. We gave our code three Gaia-like transits of it, with the times, scan directions and errors of the real track. The blind search then found it with S/N 36.8 at 0.120 au; the true distance was 0.119 au. It was 1.7 mag brighter than our body, so we also added an artificial body of T = 19.0 to the images: it was recovered with S/N 15. With TESS places as uncertain as ours, its orbit predicted the place one month later within the stated error, and the ZTF code finds it at the exact place.

**Independent code.** `verify.py` downloads everything again and repeats the main steps with separate code.

## The body

| | Value | Error |
|---|---|---|
| Semi-major axis | 1.47137 au | 0.00001 |
| Eccentricity | 0.315893 | 0.000005 |
| Inclination | 11.4263 deg | 0.0001 |
| Node | 216.6747 deg | 0.0001 |
| Argument of perihelion | 19.7921 deg | 0.0001 |
| Mean anomaly at JD 2458576.65058 TDB | 337.3030 deg | 0.0003 |
| Perihelion distance | 1.006571 au | 0.0000001 |

Heliocentric, ecliptic J2000. Fit of 34 days: chi2 48 for 86 degrees of freedom. Class: Apollo. State vector and covariance: `orbit.json`.

- **Closest approach:** 26 April 2019, 0.0238 au, expected V about 16.7.
- **Size (inferred):** H = 22.9 with the usual law and G = 0.15. That is 56, 92 or 160 m for an albedo of 0.4, 0.15 or 0.05.
- **Brightness (measured):** from 31 March to 15 April it brightened by about 1.8 mag, as the shrinking distance demands. We see no rotation in 440 single images; changes larger than about 30 percent are unlikely.
- **It fades strongly at large phase angles.** At phase 41 to 46 degrees it follows the usual law. At 81 to 87 degrees it is 2.5 mag fainter. A dark surface can explain up to 0.8 mag. The rest may come from its shape or the direction of its axis. This rests on the faint ZTF trails only.
- **Not artificial.** Light pressure is not seen: area to mass -0.001 +- 0.007 m2 per kg. Alone, this does not exclude a rocket stage, but the brightness does: the largest stages in orbits around the Sun are about 5 mag fainter.

![Figure 2](figure2.png)

*Figure 2. Left: the blind TESS search. Middle: brightness. Right: approaches to the Earth.*

## Why nobody saw it (numbers in `visibility_2019.csv`)

- It came from the far south: south of Dec -40 from 5 March to 23 April. In 2019 ATLAS had no southern station.
- It crossed Dec -30 one day before the closest approach, moving at 1,000 to 1,700 arcsec per hour, 30 degrees from a half Moon.
- With the measured fading, it was inside the limits of ATLAS on 8 nights, of Catalina on 7 and of ZTF on 5. All of them were within 10 degrees of the Galactic plane, where the surveys search little.
- In early May it was already at magnitude 21 to 22.
- Pan-STARRS had 16 dark nights in March, but at its southern edge (Dec -42 to -46).

None of 2.07 million isolated tracklets of the Minor Planet Center lies on its path. We checked 148,000 exposures of DECam, VIRCAM and OMEGACAM: none contains it.

## Who else could it be

- All 47,060 catalogue objects with perihelion below 1.4 au (list of December 2026) were integrated back to April and May 2019. The nearest one on both dates is 34 degrees away.
- The most similar orbits (2026 HT3, 2018 GS11, 2020 HL7) differ clearly, with a distance D of 0.07 to 0.09 between the orbits.
- JPL lists no known asteroid brighter than V = 20 within 0.25 degrees of the path at 14 moments between 31 March and 15 April.

## Past and future

| Approach | Distance, 300 orbits | Lunar distances |
|---|---|---|
| May 1953 | 0.049 to 0.062 au | 19 to 24 |
| May 1994 | 0.059 to 0.068 au | 23 to 26 |
| 26 April 2019 | 0.0238 au | 9.3 |
| 1 May 2035 | 0.019 to 0.024 au | 7.4 to 9.2 |
| 30 April 2101 | 0.014 to 0.017 au | 5.4 to 6.6 |

The two orbits themselves come no closer than 0.0123 au (4.8 lunar distances) between 2019 and 2126. If the ZTF points are left out, the 2035 approach stays (0.013 to 0.030 au), later ones become uncertain, and still no orbit comes closer than 0.013 au.

**How to test this:**

- **September 2028:** V = 23.7 on 29 September at RA 3.4, Dec +16.7, error 0.04 degrees (1 sigma). A large telescope or Rubin can do it.
- **Spring 2035:** easy. V = 20.7 on 30 March (RA 148.8, Dec -38.3, error 0.4 degrees), 18.8 on 19 April (150.2, -27.8, error 0.9 degrees), about 16.7 on 1 May. Expect it fainter than this after 4 May.
- Places for every day: `ephemeris.csv`. The magnitudes there use the usual law.

## What could be wrong

- The ZTF trails are faint, and we tried several searches before this one. The test that leaves out the best image was chosen after the candidate was seen; the 1,000 nulls use the final test, not the earlier attempts. The trails are not needed for the discovery, but they fix the period, and so the errors after 2019. If they were false, the values without ZTF above apply.
- For SkyMapper we had images of other nights only in i, not in g and r. Two faint stars stand 2 arcsec from the body in r, and one stands 1 arcsec from it in g. A simple centre of light is therefore biased; we fitted stars and body together. In the i image no star is closer than 4 arcsec.
- The TESS place errors come from the signal to noise, not from many repeated tests. Fit quality and the 2008 HS3 control suggest they are not too small.
- H depends on the brightness law, which fails for this body at large phase angles.

## What is new and what was known

Known: the DR4 list of unidentified sources, published without orbits or identifications. Others worked on this list before us: [ClaireBookworm](https://github.com/ClaireBookworm/sci-publications/tree/HEAD/sci/publications/02/0267e5407a05164b98c552866a661b39c3d40c419a40f0270b9196d7dcdc8fa9) (3 December 2026) showed that most of its entries are probably fixed stars joined into false tracks and listed 18 unknown moving objects, [R. Flanagan](https://zenodo.org/records/25143870) (13 December 2026) found 40 known asteroids in it, and [GoodBadBitcoin](https://github.com/macrogrants/skydex/blob/main/findings/gaia-dr4-unmatched-sso-identified.md) (13 December 2026, extended on 18 December) found known names for up to 42 objects and linked eight others to ground observations. All eight are asteroids of the main belt. None of these works names source -4157684062. As of 29 December 2026 we also searched Skydex, Zenodo and GitHub, by the number of the source and by topic, and found no earlier notice of this asteroid.

New: the identification of one of them as a near-Earth asteroid, its detections in three other archives, its orbit, the 2019 approach and the 2035 return. The method (Gaia fixes the motion, TESS fixes the distance) can be used on other short Gaia tracks.

## Files

`orbit.json`, `elements.csv`, `ephemeris.csv`, `observations_ades_style.csv` (all positions, prepared but not submitted), `null_searches.csv`, `visibility_2019.csv`, `ztf_images.csv`, `narrow_orbits.csv` (input of `verify.py`).

Data: ESA Gaia DR4, NASA TESS (MAST), SkyMapper DR4, ZTF (IRSA), JPL Horizons and DE440, Minor Planet Center.
