import json
R = "2a1283d1-0b15-488a-84bf-0670285be93c"; T = json.load(open('nodes/hd7977-no-close-flyby/node.json')).get('tag_ids', []); O = 'programs/planets/out/final_%s.json'
def q(tag, k, f='%.2f', c=1.): v = json.load(open(O % tag))[k]; m, u, l = v[2] * c, (v[3] - v[2]) * c, (v[2] - v[1]) * c; return (f + ' (+' + f + ', -' + f + ')') % (m, u, l)
def w(d, title, summary, content): json.dump(dict(parent_ids=[R], title=title, summary=summary, tag_ids=T), open(f'nodes/{d}/node.json', 'w'), indent=2, ensure_ascii=False); open(f'nodes/{d}/content.md', 'w').write(content.strip() + '\n'); assert chr(8212) not in title + summary + content
w('hd9986-jupiter-not-activity', "HD 9986: Gaia DR4 epochs support a Jupiter-mass planet at 4.2 au around a solar twin, a signal rejected in 2021 as stellar activity",
"The California Legacy Survey found an 8.5-year velocity signal in the solar twin HD 9986 (25.4 pc) and rejected it as stellar activity. Raw Gaia DR4 epochs show the star moving by the amount that orbit predicts: with the velocity orbit fixed, chi2 falls from 78.5 to 48.8, and none of 226 control stars reaches that gain. Gaia epoch images exclude a luminous binary. Joint fit: 1.07 +/- 0.08 Jupiter masses, 4.20 +/- 0.07 au, e = 0.17. Gaia covers 65% of one orbit and cannot test the phase: about 40% of wrong phases fit as well.",
f"""
# HD 9986: a Jupiter around a solar twin that was dismissed as activity

HD 9986 (HIP 7585, Gaia DR4 2585856120791459584) is a near twin of the Sun at 25.4 pc. The California Legacy Survey [1] found a velocity signal with P = 3103 d and K = 13.2 m/s and listed it as a **false positive, cause "A" (activity)**, because the velocities follow the calcium S index.

Activity cannot move the light centre of this star by 0.16 mas: its whole disc is only 0.36 mas wide. Gaia can therefore decide.

![Star motion and velocities](figure1.png)

*Left and centre: Gaia motion after removing parallax and proper motion, in nine time bins, with the joint orbit (dark) and posterior draws (light). Right: public velocities, 1997 to 2019.*

## Result

| Quantity | Joint fit (68%) |
|---|---|
| Mass | {q('hd9986', 'm_MJ')} Jupiter |
| Period | {q('hd9986', 'P', '%.0f')} d |
| Semi-major axis | {q('hd9986', 'a_AU')} au |
| Eccentricity | {q('hd9986', 'e')} |
| Inclination | {q('hd9986', 'inc', '%.0f')} deg |
| Velocity amplitude | {q('hd9986', 'K', '%.1f')} m/s |

Data: 160 velocity nights (HIRES and others [1], HARPS [2]), 60 Gaia transits, and the 1991 to 2016 mean motion from Hipparcos and Gaia [3]. Stellar mass 1.02 solar (4% error included).

## Tests

**Fixed orbit.** Velocities alone set period, phase, eccentricity and amplitude. Gaia may choose only the two angles that orient the orbit.

| Model | chi2 (60 transits) |
|---|---|
| Single star | 78.5 |
| Constant pull from a distant companion | 68.7 |
| Velocity orbit | **48.8** |

**False alarms.** The same orbit fitted to 226 velocity-quiet G and K stars makes 89% of them worse. The largest gain is 18.7, against 29.7 here. We tested 35 velocity signals without a published planet; two passed, this one and HD 85488 b.

**Luminous binary.** Horch et al. [4] flagged HD 9986 as "suspected nonsingle" from one speckle night in 2000, without a separation; 63 of their 230 stars got that flag. The Gaia images settle it. A near-equal binary with this period would be 0.21 arcsec wide. A pixel-level fit [5] finds no pair (chi2 gain 0.1 per window); an injected twin gives 2,264 and a 10% companion 87. The DR4 residual image shows nothing within 6.8 magnitudes at 0.15 to 0.3 arcsec, ordinary among 24 controls.

**Wide companion.** Gaia lists a faint source (G = 16.7) 2.3 arcsec away. If bound, it could cause a similar curvature, but a constant pull conflicts with the Hipparcos-Gaia motion (chi2 19.2 for 2 degrees of freedom) and implies a velocity drift near 6 m/s/yr. We measure 0.22 ± 0.12.

**Activity cycle.** Spectropolarimetry from 2008 to 2023 [6] finds magnetic and S-index evolution on 5 to 6 years, not 8.5.

## What is not proven

- Gaia covers 65% of one period. It supports a non-linear motion of the right size, not the period or phase. With orientation refitted, about 40% of wrong phases fit as well. HD 9986 would not have been found by a blind Gaia search.
- The velocities do correlate with the S index (Spearman 0.72). Its amplitude at this period is only 0.004. By rough solar scaling that is about 5 m/s peak to peak, against 27 observed, so activity could bias the mass by up to about 20%. This is an estimate.

The next velocity extremes, or the full Gaia mission data, would settle the orbit.

## Reproduce

`python verify.py` refits everything from `data/` with code independent of the search pipeline. `--raw` compares the table with raw Gaia epochs. `data/null_orbit.csv` holds the control stars, `data/images.csv` the image tests.

[1] Rosenthal et al. 2021, ApJS 255, 8. [2] Trifonov et al. 2020, A&A 636, A74. [3] Brandt 2021, ApJS 254, 42. [4] Horch et al. 2002, AJ 124, 2245. [5] Marquart 2026, arXiv:2612.32202. [6] Bellotti et al., arXiv:2412.09365.
""")
w('hd85488-b-true-mass', "HD 85488 b (GJ 371 b): Gaia DR4 epochs independently confirm the planet and give its true mass, 2.0 Jupiter",
"HD 85488 b was announced on 2026-12-16 from 34 Keck velocities (Binnenfeld 2026), with a minimum mass only. A blind search of raw Gaia DR4 epochs, run without knowledge of that paper, found the same star wobbling at 389 d, and a joint fit to 11 older velocities gave 402.7 +/- 1.6 d against the published 402.59 d. Fitting Gaia with all 34 velocities gives a true mass of 2.00 +/- 0.17 Jupiter, inclination 31 +/- 3 deg and 0.94 au. The orbit is in no DR4 table.",
f"""
# HD 85488 b: true mass and inclination from Gaia DR4 epochs

Binnenfeld [1] announced HD 85488 b on 2026-12-16 from 34 Keck/HIRES velocities: P = 402.59 (+0.90, -0.83) d, K = 36.8 m/s. Velocities give only a minimum mass, and Gaia DR4 publishes no orbit for this K dwarf (GJ 371, HIP 48411, Gaia DR4 3847128380281953664, 20.5 pc).

We found the same planet from the other side. Our blind search of raw Gaia epochs flagged the star before we knew of the paper. The two detections are independent, and together they fix the full orbit.

![Folded star motion and velocities](figure1.png)

*Gaia motion (left, centre) and HIRES velocities (right), folded on the joint period. Light lines are posterior draws.*

## Result

| Quantity | Joint fit (68%) |
|---|---|
| True mass | **{q('gj371', 'm_MJ')} Jupiter** |
| Inclination | {q('gj371', 'inc', '%.0f')} deg |
| Period | {q('gj371', 'P', '%.1f')} d |
| Semi-major axis | {q('gj371', 'a_AU', '%.3f')} au |
| Eccentricity | {q('gj371', 'e')} |
| Velocity amplitude | {q('gj371', 'K', '%.1f')} m/s |

The velocities are from the updated HIRES catalogue [2]. Stellar mass 0.684 solar from the K-band luminosity (4% error included); a mass of 0.725, as in [1], raises the planet mass by about 4%.

## Evidence

1. **Gaia alone.** Best period 388 d. chi2 is 40.7, against 186.7 for a single star and 185.4 for a constant pull (55 transits). The joint orbit has 43.5.
2. **Blind agreement.** Before learning of [1], our joint fit to 11 velocities published in 2017 gave P = 402.7 ± 1.6 d and K = 38.6 m/s.
3. **Splits.** Both Gaia telescopes prefer the joint orbit (115.8 to 32.3, and 61.7 to 11.9).
4. **Images.** A near-equal binary with this period would be 58 mas wide. A pixel-level fit [3] finds no pair (chi2 gain 0.08 per window); an injected twin gives 91 and a 10% companion 5.9.

## Limits

- The 55 transits are only 26 visits. With residual signs flipped per visit, no trial in 1,000 matches the observed chi2 drop (0.78 against a maximum of 0.66), but the extrapolated false-alarm probability is 5e-5 per star, or about 0.2 for our 4,353-star search. Gaia alone would be a candidate; the velocities make it certain.
- The period is near one year. Scan-angle terms absorb half of the Gaia signal, though its period survives.
- Gaia alone prefers a larger inclination and mass. The velocities pull the joint solution to 31 deg.

## Reproduce

`python verify.py` refits everything from `data/` with code independent of the search pipeline. `--raw` compares the table with raw Gaia epochs.

[1] Binnenfeld 2026, arXiv:2612.26186. [2] Teklu et al. 2025, A&A 702, A68. [3] Marquart 2026, arXiv:2612.32202.
""")
w('two-planets-nearby-m-dwarfs', "Two cold planets around nearby red dwarfs from Gaia DR4 epochs: a Jupiter at GJ 10840 and a sub-Saturn at GJ 362",
"Gaia DR4 publishes only accelerations for the red dwarfs GJ 10840 (14.0 pc) and GJ 362 (11.9 pc). Correcting a colour-dependent offset between Gaia's telescopes and adding the 1991 Hipparcos position resolves both into planets: GJ 10840 b with 0.93 +/- 0.08 Jupiter masses at 3.2 au, and GJ 362 b with 69 +/- 8 Earth masses at 2.1 au. Gaia images exclude luminous binaries, and the same blind search found HD 85488 b independently of its discovery paper. GJ 10840 has no public velocities; GJ 362's orbit covers little more than one period.",
f"""
# Two cold planets around nearby red dwarfs

Gaia DR4 lists only an acceleration for GJ 10840 (HIP 28035, Gaia DR4 2910909931633597312) and GJ 362 (HIP 47650, 1071195187567668480). We find no planet claim under any of their names in the NASA Exoplanet Archive, the DR4 papers or arXiv through 2026-12-21.

Two additions turn the accelerations into orbits: a correction for the colour-dependent offset between Gaia's two telescopes, which reaches 0.2 mas for red stars, and the 1991 Hipparcos position [1].

![GJ 10840](figure1.png)
![GJ 362](figure2.png)

*Star motion after removing parallax and proper motion, in time bins, with the best orbit and posterior draws. GJ 362 also shows its velocities.*

## Results

| | GJ 10840 b | GJ 362 b |
|---|---|---|
| Distance, stellar mass | 14.0 pc, 0.51 solar | 11.9 pc, 0.43 solar |
| Mass | {q('gj10840', 'm_MJ')} Jupiter | {q('gj362', 'm_ME', '%.0f')} Earth |
| Period | {q('gj10840', 'P', '%.0f')} d | {q('gj362', 'P', '%.0f')} d |
| Semi-major axis | {q('gj10840', 'a_AU')} au | {q('gj362', 'a_AU')} au |
| Eccentricity | below {json.load(open(O % 'gj10840'))['e'][4]:.2f} (97.5%) | below {json.load(open(O % 'gj362'))['e'][4]:.2f} (97.5%) |
| chi2, single star | 1113.8 (118 transits) | 200.3 (102 transits) |
| chi2, constant pull since 1991 | 844.4 | 175.2 |
| chi2, orbit | **108.5** | **96.8** |
| False alarm per star, by visit | 5e-17 | 1e-6 |

The false-alarm probabilities flip residual signs per visit (2,000 trials) and extrapolate the tail. For the 4,353 stars searched, GJ 362 has a chance of about 0.5% of being a fluke.

## Why we trust them

- **Blind validation.** The same search flagged HD 85488 at 389 d, and our joint fit gave 402.7 ± 1.6 d. We then learned that the planet had just been announced from velocities, at 402.59 d [2]. It also recovers GJ 876 b, TZ Ari b, GJ 849 b, GJ 463 b and GJ 649 b.
- **Not binaries.** Both stars are 0.6 to 0.7 magnitudes brighter than the median star of their colour (scatter 0.4), as an equal pair would be, so we tested this directly. A twin with these periods would be 0.22 to 0.28 arcsec wide. A pixel-level fit [3] shows chi2 gains of 4.6 and 5.2 per window, normal for red stars (68% range 1.9 to 5.9). An injected twin gives over 1,500, a 10% companion 75 or more.
- **Injections.** For 60 synthetic planets like GJ 10840 b in real quiet stars, fitted masses are unbiased (median ratio 1.02) and the 68% interval holds the truth 67% of the time. Periods come out 6% long, and their 95% interval covers 88%.
- **Splits and control.** Both telescopes separately prefer each orbit. GJ 360, a wide companion of GJ 362 observed in the same scans, shows no such signal.
- **Second sampler.** An independent method that integrates the orbit shape analytically gives 0.93 (+0.08, -0.06) Jupiter and 2876 (+321, -361) d for GJ 10840 b.
- **Velocities of GJ 362.** The Gaia-only orbit predicts the 27 CARMENES nights [4] with amplitude 0.88 ± 0.26 of the expected value (p = 0.001 for shuffled nights).

## Limits

- GJ 10840 has no public precision velocities. The expected amplitude is about 12 m/s. From Gaia epochs alone the period is 3280 (+870, -550) d and the mass 1.02 (+0.20, -0.12) Jupiter.
- The phase match of GJ 362's velocities is weak by itself (p = 0.19 when slid in time). Gaia alone gives 2116 (+1107, -408) d; the velocities select the shorter period. One activity indicator (line width) follows the orbit mildly (p = 0.03), but activity cannot cause 85 uas of motion.

## Reproduce

`python verify.py` refits everything from `data/` with code independent of the search pipeline. `--raw` compares the table with raw Gaia epochs. `data/images.csv` holds the image tests.

[1] Brandt 2021, ApJS 254, 42. [2] Binnenfeld 2026, arXiv:2612.26186. [3] Marquart 2026, arXiv:2612.32202. [4] Ribas et al. 2023, A&A 670, A139.
""")
print('ok')
