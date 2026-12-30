# programs/solarsystem log

## 2026-12-22 Start: novelty search and forecast

### Novelty (arXiv through 2026-12-22, DR4 papers, Flywheel mirror)
- Flywheel mirror (`data/flywheel_all.md`): no node on asteroid dynamics, Yarkovsky, dark comets, hidden masses or gravity from asteroids.
- DPAC "Dynamical and physical properties of small bodies from epoch astrometry" (2612.04628): 87 asteroid masses from encounters,
  718 binary candidates, moons, comets. It states that a search for undetected non-gravitational forces and dark comets
  "requires a dedicated investigation" and does none. Orbit fits have no non-gravitational terms and only 22 asteroid perturbers.
- DPAC families (2612.04578): family ages still calibrated by scaling the Yarkovsky drift of the near-Earth asteroid Apophis.
- DPAC photometry (2612.05482): 55,519 spin solutions with sense of rotation in `sso_source` (91% sense agreement with DAMIT).
- Dark matter density from DR4 asteroids: already done, 2612.31722 (Tsai, limit 8.9e-15 kg/m3). Question 3 (dark matter) is taken.
- Yarkovsky in the main belt: never detected directly (2023 A&A DR3 search: none; Hung et al. PSJ "Detectability of the Yarkovsky
  Effect in the Main Belt": individual detection not possible with DR3). No population stack against spin sense found.
- MOND quadrupole: Cassini limit updated in 2602.17884. Forecast below: asteroids lose.

### Choice
1. **Main-belt Yarkovsky effect measured directly** by stacking the transverse acceleration A2 of tens of thousands of asteroids
   against their spin obliquity (cos gamma) and size. Expected S/N per object 0.1 to 0.3, so 10 to 30 for the stack. The sense of
   rotation comes from photometry, so it is independent of the astrometry, and no astrometric systematic knows it.
   Pay-off: calibrates the clock behind all asteroid family ages.
2. **Hidden outgassing in the main belt**: same fits, individual A1, A2, A3. A 1 kg/s jet on a 1 km body gives about 3e-12 au/d2, while
   the expected A3 sensitivity is near 1e-13 au/d2 (at 1 au, r^-2 law). Telescopes see down to about 0.1 to 1 kg/s.
Not chosen: gravity tests (planetary ranging wins by orders of magnitude for Q2, beta, gamma), dark matter density (published).

### Facts about the data (from the DR4 documentation)
- `ra, dec`: aberration removed; light deflection, light time and photocentre shift NOT corrected. `epoch` is TCB at Gaia, days since JD 2455197.5.
- Use `astrometric_outcome_ccd = 1`. `phase_angle` is in radians. State vectors are heliocentric ICRF, TCB.
- Use Gaia's geocentric vector plus the DE440 Earth, not `x_gaia` (INPOP19a barycentre differs from DE440 by of order 100 km).

### Pipeline (all in `programs/solarsystem/src/`)
- `download.sh` (bulk tables, md5 checked, done), `ephem.py` (DE440 + 373 perturbers of sb441-n373s at Gauss nodes, TCB units),
  `core.py` (numba order-16 collocation integrator + variational equations + observables), `fit.py` (per-object Gauss-Newton),
  `runbin.py k 3` / `runall.sh` (production, checkpoint per bin in `data/solarsystem/fit/bXX.npz`), `mkcat.py` (physical catalogue `cat/phys.parquet`).
- Integrator check: reproduces the JPL ephemerides of Ceres-class perturbers to 0.1 to 0.4 km over 2.7 yr (limit: noise of the DE440 Sun
  velocity used as starting value). First asteroids: post-fit transit residuals 0.3 to 0.6 mas at G 14 to 17, reduced chi2 1 to 4.
- Bug found and fixed on the way: solar velocity vector was one component long (100 mas residuals). 
- Positive control (`control_nea.py`): 44 near-Earth asteroids with a JPL A2: Gaia/JPL slope 1.40 +- 0.45, pull rms 0.82.

### 2026-12-22 11:30 Change of plan
- **Scooped on the Yarkovsky stack.** Zenodo 25466873 (Bayraktar, 2026-12-21, AI assisted, not refereed): A2 follows cos(gamma), 8.2 sigma, 133k asteroids,
  DR4 plus MPC 1995 to 2026. Gaia alone gives them only 0.23 +- 0.14 of the Bennu scaling. My own Gaia-only errors confirm that Gaia alone is
  too weak (sigma(A2) = 2.5e-13 at H 13.5, 1.2e-12 at H 15.5, expected 2e-15 to 5e-15). Dropped as lead. The per-object forecast at the start was too optimistic by a factor of about 20 because A2 is degenerate with
  the orbital period over 1.4 revolutions.
- **New lead: explain every anomalous force.** First 20,000 fits (`ngscan.py`, `top.py`): noise model nearly perfect (robust scatter of A/sigma
  1.0 to 1.1 for H > 13, reduced chi2 1.2), and a handful of clean, very significant anomalies far above Yarkovsky, for example
  (35143) Harimoto A2 = 2.1e-13 +- 0.25e-13. Candidates: encounters with asteroids missing from the 373 perturbers, hidden outgassing,
  satellites, impacts, or an unseen mass. Plan: predict all encounters with every asteroid above 10 km, fit masses where needed
  (gives a mass catalogue and settles the "ultradense" claim for (33) Polyhymnia, 75 g/cm3 in Carry 2012), then study what is left.
- Known caveat: 8 day steps under-resolve encounters closer than about 0.02 au with the 373 perturbers. Refit all flagged objects at 1 day steps.

### 2026-12-22 11:45 Gaia-only anomalies killed by ground data; new joint design
- Masses: the published reference masses of Fuentes-Munoz+2025 (232 asteroids) replace the DE441 values. (35143) Harimoto was the wrong mass of (47) Aglaja
  in DE441 (dM/M = -0.72 +- 0.08), (6921) Janejacobs that of (63) Ausonia. Both anomalies vanish: positive control of the encounter method.
- Impulse scan (`kick.py`): one sudden velocity change per gap between visits. Several clean Gaia-only cases (133147, 118746, 38328, 204724 ...).
- `ground.py NUM`: joint fit with MPC astrometry 1996 to 2026. **It kills them**: (133147) 801 +- 117 um/s becomes 65 +- 28, (118746) -632 +- 110 becomes
  41 +- 18. So the Gaia-only cases are short term errors (bad visits, shape, satellites), not lasting changes of the orbit.
- Same test shows the joint fit reaches sigma(A2) about 1.5e-14 au/d2 and 12 to 28 um/s for impulses, 10 times better than Gaia alone.
  Zenodo 25466873 used joint A2 values only for a population stack against spin and says no single object is reliable. The tail (hidden outgassing)
  and impulses (impacts) are unsearched. That is now the programme.
- Design: `obs80.c` + `ingest.sh` (bulk MPC file, 9.1 GB, to `mpcbulk/obs.bin`, CCD ground data since 1995), star catalogue bias of Eggl+2020,
  `longtab.py` (perturbers 1995 to 2026 on 8 d and 2 d grids, trajectories of 8295 further asteroids above 10 km), `joint.py k nw`
  (one trajectory per asteroid through both data sets with partials for state, A1, A2, A3 and perturber masses; ground data as normal points per
  station and 12 days) -> `data/solarsystem/joint/bXX.npz`. `pass2.py` (Gaia only) is superseded.

### 2026-12-22 13:45 Joint pass works, error model calibrated
- `master.py` runs a pool of 3 jobs (first pass `runbin.py`, joint pass `joint.py`), restartable: `nohup .venv/bin/python programs/solarsystem/src/master.py`.
  The number of slots is in `data/solarsystem/slots`. A joint bin takes about 52 min, all 20 bins about 6 to 8 h.
- MPC bulk: 524,858,537 lines, 304,106,739 kept (CCD/CMOS from the ground since 1995, asteroids with at least 80 Gaia CCD observations).
- Fixed a crash (segmentation fault): a diverging orbit gave a NaN table index; `dense` now clamps the index (core.py, core2.py, core3.py).
- Joint residuals of single stations against Gaia orbits (`stcal.py`, `stoff.py`, `stmod.py`): Pan-STARRS nights 35 to 55 mas, ATLAS 0.14 arcsec,
  offsets of up to 0.25 arcsec for old catalogues. Model per station, coordinate and 3 years: night scatter + bias shared by a season + constant offset.
- With that model the scatter of A2/sigma is 1.04 (sign-flip null 1.02), median sigma(A2) = 3.9e-14 au/d2, median sigma of a transverse impulse inside the
  Gaia window 31 um/s. Without it the impulse list was full of single bad nights.
- `census.py BIN` (A1, A2, A3, impulses, sign-flip null, injections) -> `data/solarsystem/census/cXX.npz`; summary `cs.py FILE`. `masses.py` = global mass solution.
- Forecast for natural impacts above 5.5 sigma in 200,000 asteroids and 5.5 yr: 0.04 (JWST slope 0.97/2.66), 0.1 (slope 2.0), 0.9 (slope 2.5). A null limits the
  number of bodies near 10 m in the belt; a detection would need a steep size distribution.
- Novelty search (web, 2026-12-22): no census of non-gravitational accelerations in the main belt with an outgassing limit, no natural impact found from an orbit change.

### 2026-12-22 14:20 Restart after a crash; thresholds frozen
- 14:05 the session died: `ms.py` was run without `bin/capped`. **Every python call goes through `bin/capped`.** Joint jobs: about 2.0 GB of own memory rising to about
  3 GB at the end plus 1.8 GB of mapped files (reclaimable); b02 finished under a 4 GB cap; cap now 5G, at most 2 at once.
- `master.py` is now a detached scheduler (joint, repair, census, masses) that recognises running jobs, also orphans. Start line in its docstring.
- `repair.py`: about 5 percent of the asteroids have Gaia arcs so short that the first orbit misses the ground data by more than 3 arcsec; they are iterated (523 of 526
  converged in bin 0). Its segmentation fault in bin 2 was a **stale numba cache**: numba checks only the file of the cached function, so `gobs` in joint.py kept an old copy of
  `core3.dense` without the index clamp. Change the stamp line at the end of joint.py whenever core3.py changes.
- **Thresholds, fixed from the sign-flip null of bin 0 (10,019 asteroids, `thr.py`) before any other bin was looked at.** The real scatter of z = A/sigma is larger than in the
  null (ratios about 1.24, 1.06, 1.30 for A1, A2, A3), so z is first divided by that ratio (measured over the whole census, robust scatter). Tail extrapolated as an
  exponential (conservative, a Gaussian tail gives 5.3 and 6.4):
  - candidate: |z| > 6.5 (about 1 false alarm in 200,000 asteroids); detection: |z| > 8.5 (false alarm probability about 1 percent in the full census);
  - impulse, best transverse kick over all dates: candidate dchi2 > 38, detection dchi2 > 52; three-component impulse 66 and 90.
  - quality cut: at least 12 Gaia transits, 25 normal points, fewer than 20 percent of ground points rejected, Gaia noise factor f < 3.
  - a detection must also survive leaving out each station and each half of the data in time.

### 2026-12-22 14:30 Goal 3 (passing dark compact objects) dropped after a forecast on paper
- Local density 0.4 GeV/cm3, 270 km/s, 5 sigma kick of 150 um/s on one of 200,000 asteroids in 30 yr. A black hole of 1e21 g must pass within about 3,300 km of an asteroid;
  the expected number of kicked asteroids is about 1e-6 for 1e21 g if black holes were all of the dark matter, and 1e-10 for 1e17 g. The limit would be a million times above the
  known density, so it is not worth computing. A heavier object kicks many asteroids but crosses less than once per 1e4 yr. Planetary ranging is the better tool.
### 14:30 Goal 2: masses
- First solution with bin 0 only (5 percent of the asteroids): Ceres 62.54 +- 0.08 km3/s2 (reference 62.64), Vesta 17.316 +- 0.044 (Dawn 17.288), pull against the
  reference catalogue 0.77 robust. The method works; the error should fall by 4 with all bins.
- **The claimed ultradense asteroids.** `ultradense_carry2012.csv`: all 54 entries of Carry (2012, arXiv:1203.4336) above 8 g/cm3 (Polyhymnia 75, Ludmilla 74, Atala 48, De Sitter 450 ...).
  LaForge+2023 (EPJP 138, 812) and Kiren+2024 (EPJP 139, 547) use Polyhymnia as evidence for superheavy elements or degenerate dark matter. Rubin & Burbine 2026
  (EPJP 141, 175) answer with composition arguments only and quote the latest mass (Tang+: 1.03 +- 0.40 e18 kg, 12.5 g/cm3). Fuentes-Munoz+2025 has no measured mass for (33).
  So a measured mass that excludes this is still missing.
- `encspec.py` finds all encounters of 69 special bodies with all asteroids, `forced.py` refits the best targets with mass columns for them.
- Memory bug of the first `ms.py`: every access to a member of an npz file loads it again, and slices kept each copy alive. Load once.

### 2026-12-22 15:20 Positive controls pass
- `repair.py only data/solarsystem/ctl NUM...` + `ctleval.py` -> `controls.csv`: all 41 asteroids of the JPL list (published A2, mostly near-Earth) in our tables plus known active bodies.
  36 usable: our A2 against JPL slope 0.887 +- 0.049, pull 0.86 (robust), 1.13 (rms). Phaethon -0.065 +- 0.011 (JPL -0.063), (139359) 2001 ME1 -2.30 +- 0.24 (JPL -2.40 +- 0.19; 1e-13 au/d2).
  Not converged: 387733, 1566, 11054, 3908. 2003 RM, 133P, 288P, 433P and 2008 GO98 have no usable Gaia data.
- Known active bodies in the belt: no force found on 176P (A2 0.9 +- 0.6), Gault (-0.03 +- 0.21), 2000 SY178 (-0.5 +- 0.7), Scheila (-0.2 +- 0.5), Griseldis (0.9 +- 0.5). (3552) Don Quixote -2.8 +- 0.9.
- Census of bins 0 and 2 (19,594 good main-belt asteroids): strongest |z(A2)| 4.90 real, 4.82 null; |z(A1)| 4.95 and 5.59. A3 has a tail in bright, large bodies (521 Brixia 6.8): centre-of-light shifts, not a force.
- Tools: `final.py` (thresholds and candidate list), `vet.py NUM` (leave one station out, halves, free masses), `controls.py`, `limits.py`.
- `chainA.sh` runs controls, forced mass runs (69 special bodies, best 150 targets each) and `ultra.py`.

### 2026-12-22 16:40 Census bins 0 to 3, vetting, and a numerical limit found in very close flybys
- Census of 29,430 good main-belt asteroids (bins 0 to 3): max |z(A2)| 4.93 real, 5.16 null; |z(A1)| 4.95 and 5.67. No candidate above the frozen 6.5.
- `autovet.py` (leave out each visit, station and 3-year block, free masses): survivors with worst-case |z| > 4 are only (141531) and (139359), both with published non-gravitational
  accelerations, and shape or satellite suspects in A3: (521) Brixia, (53147), (35353). Killed by a single bad visit: 115334 (A3 z 9.4, one 2017 transit), 258338, 164725, 471928.
  (5732) 1988 WC, q = 1.32 au: A2 0.69 +- 0.11, z 5.8, below the threshold and dependent on 1998 to 2001 ground data. Note only.
- **Numerical limit (`quaderr.py`).** The integrator uses 8 nodes per 8-day or 2-day step. A flyby is resolved only if b/v is longer than about 0.15 steps (kick error 2 percent); at 5 km/s that is
  b > 0.0009 au with the 2-day step and 0.0037 au with the 8-day step. Closer flybys get a wrong kick (a factor 2 or more below 0.0002 au). `masses.quadbad` drops such targets by geometry alone
  (264 of 46,715), never by residual. This cured (445) Edna, whose impossible 0.365 +- 0.011 g/cm3 came from one flyby at 7,000 km.
- **Correction**: the blind 1067 um/s impulse of (33537) at its real 0.0001 au flyby of (389) Industria is NOT a clean positive control of the impulse scan. The flyby is real and the date is right,
  but the size of the residual kick is partly this numerical error. In the census such residual kicks can only make false alarms, never hide one below threshold elsewhere.
### 16:40 Ultradense asteroids, 46,451 targets, 351 masses solved together (`ultra.py`, `ultradense_result.csv`)
- (33) Polyhymnia 0.371 +- 0.226 e18 kg, 4.6 +- 2.8 g/cm3 with D = 53.7 km (claim 6.20 +- 0.74 e18, 75.3 g/cm3). 794 targets, leave-one-out 4.1 to 6.5, random halves 1.8 and 12.8,
  leading target (3994) with 51 percent of the weight. Same answer without all flybys below 0.003 au (4.3 +- 2.8).
- (675) Ludmilla 1.8 +- 2.3 (claim 74); (152) Atala 5.9 +- 3.7 (claim 48); (1686) De Sitter -10 +- 11 (claim 450). Most other claims above 8 g/cm3 give 1 to 5 g/cm3.
  Not constrained: 132, 234, 582, 665, 1337, 3176, 4003, 642, 706.
- Controls: Psyche 4.10 +- 0.22, Kalliope 4.20 +- 0.36, Sylvia 1.31 +- 0.08, Lutetia 3.16 +- 0.27 (Rosetta 3.4), Mathilde 4.0 +- 2.2 (NEAR 1.3), Ida 5 +- 7 (Galileo 2.6). Kleopatra 4.19 +- 0.37 is
  2.9 sigma above its satellite mass (one target, 166793, has 46 percent of the weight).
- **Prior knowledge, so the claim must be modest**: Carry (2012) himself rejected the Polyhymnia value as unrealistic; the EPM2021 planetary ephemeris has GM 0.0039 +- 0.0090 km3/s2 (0.058 +- 0.135 e18 kg);
  Fan Li's unrefereed 2023 estimate is 1.03 +- 0.40 e18 kg; Ludmilla was already corrected in 2019 (SiMDA 3.99 +- 1.94 g/cm3). New here: a direct deflection measurement for the whole list at once.
- Running: `massinj.py`, the claimed masses injected before the robust fit, plus 200 sign-flip nulls per body.

### 2026-12-22 16:55 Injection and null of the ultradense masses; independent refit agrees; plan for the node
- `massinj.py`: the claimed mass was added to the raw residuals of every forced target before the robust fit: recovered fraction 0.95 to 1.00 for all 54 claims (Polyhymnia 0.957: 21.3 of 22.3
  units), so outlier rejection cannot hide such a mass. Sign flips of whole visits and seasons: scatter 0.6 to 1.06 of the formal error (Polyhymnia 1.06). Table `ultradense_injection.csv`.
- The public SiMDA catalogue (astro.kretlow.de, read today, copy in `data/solarsystem/simda/cat.csv`) still lists 75.32 +- 9.72 g/cm3 as the only value for (33); it goes back to the INPOP10a planetary
  ephemeris. 21 main-belt asteroids there are above 8 g/cm3. Our masses of 44 ordinary bodies agree with SiMDA (pulls up to 2.4, most below 1).
- `chainB.sh` (log `data/solarsystem/chainB.log`): the five impossible densities of SiMDA not yet measured (235, 282, 332, 767, 1428): encounters `spec2/`, fits `forced2/`, masses `massf2/`.
  When massf2 exists it replaces massf for the same targets.
- `nodes/ultradense-asteroids-are-rock/verify.py`: independent code (scipy DOP853, DE440s, Horizons orbits, ESA archive, MPC API). First result: Polyhymnia from (3994) alone
  -0.53 +- 0.45 e18 kg, 15 sigma below the published value. Pipeline for the same asteroid 0.22 +- 0.32.

### 2026-12-22 20:00 Ultradense node finished; systematic of the independent check found
- The negative Ludmilla mass and the low masses of the first `verify.py` came from outdated perturber masses (JPL SB441 values for the asteroids met by the test asteroids) and from only 19 + local perturbers.
  Diagnosis on known bodies: Kalliope from (4181) came out 17.8 instead of 7.8, Lutetia from (35971) 21.9 instead of 1.7. With the Fuentes-Munoz+2025 masses, all 373 SB441 perturbers and star catalogue
  debiasing: 20 refits of Vesta, Psyche, Lutetia, Kalliope, Eugenia, Sylvia, Mathilde, rms pull 1.05. Polyhymnia 0.05 +- 0.33, Atala 1.00 +- 0.59, Ludmilla -0.74 +- 0.42, De Sitter 0.14 +- 0.21 (e18 kg).
- Pipeline against 49 SiMDA rank A and B masses: rms pull 0.9, no bias; so its formal errors are honest (`data/solarsystem/refcheck.csv`, script `data/solarsystem/t1.py`).
- Claimed masses injected into the raw data are recovered by verify.py at 97 to 103 percent. `bin/cleanverify` passes in 12.4 minutes.
- Rebuild order when all bins are in: `ultra.py`, `mknode_ultra.py`, `data/solarsystem/mkv.py`, then cleanverify, then the numbers in content.md and node.json.
- `limits2.py` -> `limits_mbc.csv`: census limits in units of the measured JPL forces of the main-belt comets 238P and 358P.

### 2026-12-22 20:30 Gravity tests with all asteroids: forecast, then dropped
- `grav.py` fits, per asteroid, small drifts of the orbit (GR precession, solar J2, Gdot, star frame spin, extra belt mass, dark density) from the stored partials. Test on 2,012 asteroids of bin 0, scaled to 200,000.
  Errors marginalise over the other parameters. Published limits from memory of the ephemeris literature (Genova+2018, Fienga+ INPOP, Pitjeva+), order of magnitude only.

| Quantity | Forecast 1 sigma, 200,000 asteroids | Published | Decision |
|---|---|---|---|
| GR perihelion precession, fraction | 1.3e-3, so PPN beta 4e-3 | beta about 2e-5 to 7e-5 | drop, 100 times worse |
| PPN gamma | only through the same precession, 2e-3 | 2.3e-5 (Cassini) | drop |
| Drift of GM Sun, per yr | 6e-13, and 3.7 sigma systematic already in 1 percent of the data | about 1e-13 | drop |
| Yukawa, range 1 to 3 au | alpha 5e-11 to 9e-11; 1e-9 at 0.1 au; 6e-10 at 10 au | about 1e-10 near 1 au (Mars ranging) | equal at best, systematics larger; drop |
| Equivalence principle, C against S towards the Sun | 2e-10 statistical; measured C -2.1e-9, S -4.4e-9, flipped data up to 1e-9 | 1e-13 (lunar laser ranging) | drop: centre-of-light shifts act like a radial force |
| Mass hidden in the belt | 1.5e-11 solar masses | 1e-11 (ephemerides) | drop |
| Dark density | 1e-19 g/cm3 | about 1e-20 to 1e-19 | drop |

- GR itself: extra precession 0.010 +- 0.013 of the GR value from 2,012 asteroids. Consistent, but not competitive.

### 2026-12-22 21:00 Blind ranking, vetting and unseen masses (11 bins, 99,322 asteroids)
- `rank.py` -> `ranking.csv`: all asteroids, five statistics, probability from the pooled sign-flip null, multiplied by asteroids x statistics. **Blind controls**: rank 1 of 99,322 is (139359) 2001 ME1
  (A2 -2.30 +- 0.24, JPL -2.40; found to be a covertly active comet in SOHO images, arXiv:2601.00060). (141531) 0.22 +- 0.03 (JPL 0.24), (86667) 0.10 (0.13), (86666) -0.21 (-0.21) and
  Phaethon -0.065 +- 0.011 (-0.063) come out among the first 16: Yarkovsky drifts and an active asteroid recovered without being asked for.
- `autovet.py` now takes objects and statistic from ranking.csv. Main-belt objects near the top die by leaving out one visit (115334, 80392, 171174, 179344 ...). (5732) depends on the years 1998 to 2001.
  Survivor (7121): three-component impulse 135 (7.8 sigma in the worst case), but no force (A2 0.3 +- 0.5): its Gaia residuals swing by 5 mas (8 km) in 2016.4 to 2017.0 and are quiet in 2015.
  Suspect: satellite or very irregular body, not a push. Not followed up. (35353) and (10359) look alike.
- `hide.py`: a known body is removed from the model and must be found by the blind impulse scan. Hidden Psyche (2.4e19 kg) is pointed to by 40 asteroids above the detection threshold (11 bins),
  Kalliope (7.8e18) by 2, Eugenia (6e18) by 1, Lutetia (1.6e18) by 1. All 20 bins will double this: an unseen body above about 1e19 kg (1 percent of Ceres) on a belt orbit would not be missed.
- Stacking residual accelerations on a grid in space: forecast on paper. A bound body moves around the Sun in 4 yr, so the grid must be in orbits, not places. Only flybys wider than the orbit uncertainty
  (0.2 au) can be stacked, which keep a few percent of the mass information (error about 1.5e18 kg instead of 0.2e18), and 1e5 to 1e6 templates need 7 sigma: the limit is again 1e19 kg. No gain over the scan. Dropped.
- When all bins are done, `chainC.sh` runs final, rank, autovet, limits, limits2, masses, node data and hide.

### 2026-12-22 20:20 Novelty fix of the ultradense node, independent check of the census (11 bins)
- Ultradense node, what was known: Fuentes-Munoz+2025 (DOI 10.3847/1538-3881/ae0cc9) measured 16 of the 66 claims (agreement rms 0.9). It lists Polyhymnia, Atala, Mombasa with masses assumed from size and
  class, Ludmilla with a starting value and no result, and not De Sitter. Text and perturbers.csv labels corrected. These edits came after the clean check, so `bin/cleanverify` must run again.
- Census node `nodes/no-hidden-comets-in-main-belt/`: data tables and figure from `mknode_census.py`, `verify.py` from `data/solarsystem/mkverC.py`. content.md and node.json still to write.
- First run of that verify.py (437 s, not a clean check; A2 in 1e-13 au/d2): 141531 0.251 +- 0.032, 86667 0.118 +- 0.015, 86666 -0.220 +- 0.033, Phaethon -0.059 +- 0.009, all near JPL.
  139359 gives -2.714 +- 0.097 against JPL -2.40 and pipeline -2.30 +- 0.24: about 3 of its own formal errors off, so that error is too small (real comet forces do not follow r^-2 exactly). To be stated in the node.
  20 random main-belt asteroids: rms 1.02 sigma, largest 2.24. Injected 10 sigma forces come back at 99 to 100 percent.
- In the pooled ranking Phaethon (5.8 sigma) and 86666 (6.3) are below the 6.5 sigma candidate line; only 2001 ME1, 141531 and 86667 pass it. The first two count as recovered because their values match JPL.
- Next: when `chainC.sh` ends, rerun `mknode_census.py`, write the text, run cleanverify on both nodes.

### 2026-12-22 22:00 Family clocks: rules written before any look at A2 against position in a family
**Novelty.** No paper found that dates a family from measured drifts (searches of arXiv and Zenodo to 2026-12-22). DR4 families (2612.04578) and all V-shape ages scale the drift of Apophis or Bennu.
Zenodo 25466873 already compared the outer and inner sides of families: 0.11 +- 0.04 in its units with 26,616 members (2.7 sigma), 1.96 sigma in its first sample; about 0.07 expected from its spin result; no ages,
"we do not claim that the spreading of families has been seen". I knew this result before writing these rules, so this is not a fully blind test of the sign. New here would be: ages, one per family and one common scale.

**Forecast** (`famclock.py`, reads only the A2 errors; table `famclock_forecast.csv`). Members: SsODNet family lists and proper elements. Ages and V widths: Spoto+2015 (24 families), Flora 910 Myr (Dykhuis+2014),
Eos 1274 Myr (2612.04578). Expected drift of a member = (a_proper - a_centre) / published age; no diameter enters except in the cut.
- Ejection velocities and spin flips (YORP) dilute this. Measured without A2: DR4 spin axes against position x in the V give an alignment eta = 0.97 +- 0.03 (after correcting for 10 percent wrong senses of rotation),
  0.73 when weighted like the drift statistic. So the present spin still follows the position; the dilution is mild.
- Combined S/N for 20 bins: 7.8 if the published ages (Bennu drift) are right; 3.5 if the drift is 0.44 of it (Zenodo, DAMIT axes). Families with ideal S/N above 2: Vesta 4.4, Massalia 4.0, Hungaria 4.0, Flora 3.7, Erigone 2.1.
- The gate (look above 4, close below 3) depends on the assumed drift. Decision: look, because the test asks whether the published ages are right, and that hypothesis gives 7.8. If they are wrong by 2 the data can say so too.

**Statistic (frozen).** kappa = weighted least squares slope of measured drift on expected drift, weights 1/sigma^2, one free constant per family and size half (split at the median diameter of the family).
kappa = 1: published ages and drift right. kappa = eta x (published age / true age). Per family: age = eta x published age / kappa.
**Cuts (frozen).** Census quality cuts; members with |x| < 1.2; the namesake removed; measured drift within 5 sigma of zero.
**Null.** (1) expected drifts permuted among members of the same family and size quarter, 5,000 times; (2) the same statistic on the visit-flipped A2; (3) on A3 (normal force) and A1; (4) on non-family asteroids with the same
proper a range and sin i within 0.05 and e within 0.05 of the family median (family halos can leak a small positive signal into this one).
**Samples.** First: bins [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 14]. Second, untouched until the first is written down here: the other bins. Claim only if the first is above 3 sigma against null 1, the second has the same sign above 2 sigma,
the combined value is above 4 sigma, and (2) to (4) are below 2 sigma. Otherwise report the limit on kappa.

### 2026-12-22 22:02 Family clocks, first look under the frozen rules: NOT a detection, the background control fails
- First sample (14 bins, 27,442 members): kappa 0.85 +- 0.12 (permutation), p 0.0002; A1 -30 +- 26, A3 0.5 +- 1.9. But 60,298 non-family asteroids in the same volumes give 0.58 +- 0.04, and the families scatter
  about the common value with chi2 57 for 24. By the rules above no claim.
- Cause (`data/solarsystem/fam/diag.py`, background asteroids only): the mean A2 is not zero but drifts smoothly with the orbit: -63e-16 at 1.9 au, -10e-16 at 2.25, +20e-16 at 2.75, +43e-16 at 2.95; also with
  eccentricity and inclination. Visit-flipped data show nothing, so it is a common systematic of the positions (Zenodo 25466873 also reports a non-zero mean A2 as an artefact). It is as large as the Yarkovsky force.
  Consequence for others: any comparison of the two sides of a family without this correction is biased, the 2.7 sigma of the Zenodo family test included. For the census it is small: 0.07 of the error of a single asteroid at 2.95 au, 0.35 for the Hungarias at 1.9 au, where it is worst.

### 2026-12-22 22:04 Family clocks, second rule (written after the first sample failed, before the corrected family values and before any look at the second sample)
- The systematic is modelled on non-family asteroids only (`famsys.py`): per belt zone, quadratic in a, e, i, H with cross terms, plus node terms (the node matters most: held-out chi2 gain 3,451 against 1,877,
  so the origin is errors of the ground positions on the sky). Model "+ node, perihelion" chosen by held-out chi2 (the name is wrong: it has node terms only, no perihelion). Six models were tried.
- Held-out background after correction: 0.105 +- 0.038, the same for the three richest models. Family halo members missing from the lists would give a positive value like this, but so would a remaining systematic. Unknown.
- **kappa2** = the same slope after subtracting the model from A2. The first sample is now exploratory (the rule was made after seeing it). **Test: second sample (bins not in the first list), once, when they are done:**
  kappa2 minus the background value of the same sample above 2 sigma, and combined sample above 4 sigma with the background value subtracted and its error added. Quoted range: with and without subtraction, and models 3 to 5.
- First sample with the second rule (exploratory): kappa2 0.355 +- 0.125 (models 3 to 5: 0.35 to 0.38), minus background 0.25 +- 0.13 (1.9 sigma). Flipped data 0.003 +- 0.113. Families scatter with chi2 46.5 for 24
  (p 0.004), so there is still an unmodelled error: inflate by 1.4. Published ages with the measured alignment predict 0.73. Most of the raw 0.85 was the systematic. No family has a usable own age.
- Waiting for the second sample: `MEM=5G bin/capped .venv/bin/python programs/solarsystem/src/famlook2.py second`, then `all`. Run each once.

### 2026-12-22 22:06 Census node text written with fillable numbers
- `src/census_content.md` (template) and `src/mknode_ctext.py` (fills content.md and node.json from census.csv.gz, JPL file, `cache/raw_check.csv`, `hide.log`). Limits are rounded down, never in our favour. Now filled with 11 bins.
- Order after `chainC.sh`: `mknode_census.py`, `data/solarsystem/mkverC.py`, `verify.py`, `mknode_ctext.py`, then `bin/cleanverify no-hidden-comets-in-main-belt`. The clean check has not been run yet.
- Weak point found while writing: if every body had the same gas production as 238P (not the same active fraction), only 50 outer-belt asteroids could show it and the outer-belt limit is 1 in 16. Stated at the top of the node.

### 2026-12-22 22:15 Family clocks: final rule for the untouched bins (requested by the coordinator, written before they are opened; bins 13, 15 to 19 have no family value computed)
- **Statistic**: family slope minus held-out background slope, correction model "+ node, perihelion" refitted on the background of the sample used (`famlook3.py`). First sample: 0.355 - 0.104 = 0.250.
- **Error**: whole families are resampled (5,000 times), for the family slope and for the background regions; each error is not allowed below the formal one; added in quadrature. First sample: 0.147 and 0.058, together 0.158,
  so 0.25 +- 0.16 (1.6 sigma, not the 1.9 quoted earlier). A fitted scatter between families gives tau 0.76 around a mean of 0.67 +- 0.27: the families do not agree with each other.
- **Attenuation from injection** (drift = published Bennu-scaled drift x cos(obliquity); DR4 axes for 28 percent, a donor at a similar place for the rest; divided by 0.8 for wrong senses; flipped-data noise; full correction).
  Injected 0, 0.5, 1 times the published drift come back as 0.00, 0.29, 0.58 if only families drift, and -0.01, 0.20, 0.38 if the background asteroids drift too, which is the realistic case (their own drift enters the
  correction). So the published ages predict 0.38 to 0.58, not 0.73.
- **Power, stated in advance**: expected error about 0.24 for the new bins and 0.13 for all bins. If the published ages are right, the new bins give 1.6 to 2.4 sigma and all bins 2.9 to 4.4. A failure therefore does NOT
  show that the published ages are wrong.
- **Rule**: new bins above 2 sigma AND all bins above 4 sigma, both with these errors. The new bins alone are the only clean number and are quoted first. One run each. If it fails the idea is closed; no third rule.

### 2026-12-22 22:20 The smooth background A2: where does it come from? (written before looking at the DR4-only values)
- Size: rms 107e-16 au/d2 over 92,388 non-family asteroids, 63 sigma in the joint fit. **Forecast for DR4 positions only**: 14.5 sigma for the whole pattern, so DR4 alone decides.
- Test (a): lambda = projection of the DR4-only A2 on the joint pattern. 1: the pattern is in the Gaia data or in the real sky. 0: it is made by the ground data. (b) refits with Gaia plus ground data before 2010 only, after 2010 only;
  RA only, Dec only (a real force must give the same in both); by survey; by declination of the observation. Zenodo 25466873 reports that its mean A2 changes sign between RA and Dec.
- Limits of the test: the mean Yarkovsky force of the background is real if spins are not balanced between prograde and retrograde; a true pattern of a few 1e-16 is possible.
- Result (a), `sysmap.py gaia`: lambda from DR4 positions only = 0.12 +- 0.07 (expected 1 if the pattern were in the sky or in Gaia). Bright and faint, all zones: 0.0 to 0.3. **The ground data make the pattern.**
- Zenodo 25466873 check, plan (written before running): its archive ships A2 for the 51,389 asteroids with a DR4 axis, not for all 26,616 family members. So: (i) their selection and statistic (families of 50 or more, centre = brightest
  member, inner third dropped, X = side x expected force, constants per family and G slice) on their own A2 for the members with an axis; (ii) the same on our A2 for all members of the first 14 bins; each with the
  background control (non-family asteroids in the same boxes, same statistic), before and after the smooth correction fitted on non-family asteroids.

### 2026-12-22 23:55 All 20 bins: final ranking settled by hand, hidden mass control
- 199,698 asteroids, 198,604 ranked, 195,239 good main belt. Main belt |A2|: one object above 6.5, (401878) with 7.5; next largest below 5.5. Null maximum 5.31.
- **(401878) rejected by the frozen leave-one-out rule**: one single Gaia transit (2018.619) makes it. A2 -3.80 +- 0.48 becomes 0.18 +- 0.62 without it. The same for 80392 (2018.610), 252478 (2018.612), 171174 (2018.603), 232412 (2018.669)
  and 115334 (2017.632): each has one isolated transit there that carries the lever arm. Not a bad day of Gaia: in 522,000 transits no quarter-day has a raised scatter (`gaiadays.py`), so these are wrong single transits.
- Recovered blind, now with 20 bins: 139359 rank 1, 17511 rank 2 (0.179 +- 0.019, JPL 0.18), 141531, 152637 (-0.209 +- 0.027, JPL -0.22), 86667, 86666, Phaethon, 10115 (-0.087, JPL -0.083).
- (141498) 2002 EZ16: A2 -0.142 +- 0.019, stable (-0.147 +- 0.037 without 2025-2028, the weakest case). Diameter 0.74 km (assumed in Greenberg+2020): A2 x D = -0.105, half of Bennu, so ordinary Yarkovsky for a rock of normal density.
  Prior art: Greenberg+2020 (arXiv:1708.05513) lists it with a weak drift; no value in the JPL table. An improvement of a known weak case, not a new class.
- (5732): A2 0.69 +- 0.11, but 0.47 +- 0.24 without 1998-2001. Diameter of several km, so it would be far above Yarkovsky; it rests on the old LINEAR-era data. Not claimed.
- Hidden mass: with all bins Psyche (2.4e19 kg) is pointed to by 90 asteroids above the detection threshold, Iris 22, Hebe (1.24e19) 9, Thisbe (8.8e18) 6, Kalliope 2, Eugenia 2, Lutetia 1, **Camilla (1.16e19) 0**.
  So the earlier statement "above 1e19 kg would not be missed" is wrong for the outer belt. Safe: above 1.5e19 kg (Iris) in the inner belt, above 2.4e19 kg (Psyche, 2.92 au) out to about 3 au; no control beyond.

### 2026-12-22 23:57 Which ground data make the smooth false A2 (`sysmap.py refit 5`, 17,577 non-family asteroids; Gaia plus the named part of the ground data)
lambda = share of the joint pattern (1 = all): all 0.97 +- 0.04; DR4 only 0.12 +- 0.07 (all 92,388); before 2010 0.85 +- 0.06; after 2010 0.98 +- 0.05; after 2018 0.83 +- 0.06; RA only 0.87 +- 0.04; Dec only 1.32 +- 0.09;
Pan-STARRS 1.19 +- 0.06; LINEAR 1.26 +- 0.10; Catalina 0.62 +- 0.09; ATLAS -0.17 +- 0.13; others 0.58 +- 0.06; **Dec > 15: 1.60 +- 0.07; Dec < -5: -0.23 +- 0.07**; Gaia star catalogues 0.81 +- 0.06, older catalogues 0.87 +- 0.06.
- So: not the star catalogue, not one survey, not one epoch. It depends on where in the sky the asteroid was observed. Size: A2 of 1e-14 is about 6 mas after 15 years at 2.5 au, far below the known station errors (20 to 100 mas).
- Open: errors of ground positions with declination and season, or an error of the force model that all surveys see. **Discriminating test (written before running)**, `sysbias.py`: solve all position offsets as functions of survey, 5-year epoch,
  declination and right ascension from half of the asteroids (even numbers), with the orbit AND A2 of every asteroid free, so that the offsets do not know the pattern. Apply them to the other half (odd numbers).
  If the pattern vanishes there, it is position error and the offsets are the correction; if it stays, the force model is suspect.
- Zenodo 25466873 (`zenfam.py`): their own published A2 of 33,449 non-family asteroids has a smooth pattern too (rms 70e-16, held-out chi2 gain 1,420; projection on our pattern 0.45 +- 0.02). Their side test on the 10,907 family members
  with an axis: 0.12 +- 0.07 (families resampled 0.10); the same test on background asteroids in the same boxes: 0.27 +- 0.06 (0.09); difference -0.14 +- 0.14. On our A2 with their full selection (27,878 members): family 0.40 +- 0.08, background 0.34 +- 0.08.
  So a family side signal of that size is not specific to families. Their full sample of 26,616 has no public A2, so their 0.11 +- 0.04 itself is not tested. Their spin result survives: 0.261 +- 0.028 becomes 0.216 +- 0.027 after removing the pattern.

### 2026-12-23 00:25 Both nodes refreshed with 20 bins
- `ultradense-asteroids-are-rock`: cleanverify exit 0 (750 s). Polyhymnia 0.27 +- 0.20 e18 kg, 3.3 +- 2.5 g/cm3 (1,469 test asteroids); raw check 0.05 +- 0.36. Controls rms 1.12 (errors enlarged by it). Against SiMDA A and B: rms 1.37, of which one body,
  Thisbe 8.78 +- 0.11 against 7.27 +- 0.14 (Fuentes-Munoz+2025: 8.76, so the catalogue value looks wrong); without it 0.68. Text and node.json updated after the clean check, verify.py and data unchanged.
- `no-hidden-comets-in-main-belt`: 20 bins, limits 1 in 6,600 (outer) and 1 in 52,000 (belt) for the active fraction of 238P, 1 in 38 (outer) for its gas production. verify.py now also rejects (401878) from raw data
  (-2.4 +- 0.7 with, 0.6 +- 0.7 without the transit of 2018.62) and checks 7 known objects. cleanverify running.
- `sysbias.py` running through `chainD.sh` (solve, merge, apply; logs `data/solarsystem/sb_*.log`).

### 2026-12-23 00:29 The false force is position error: the correction removes it in asteroids it never saw (partial, 12 of 20 bins applied)
- `bin/cleanverify no-hidden-comets-in-main-belt`: exit 0 (487 s). Both nodes are ready.
- `sysbias.py merge`: 99,290 even-numbered asteroids, chi2 gain 1,617,249 for the offsets of 20 station groups, 5 epochs, 7 declination knots and 4 right ascension terms. Table `data/solarsystem/sb_merge.log`.
  1. Declination: Pan-STARRS F51 +46 mas at Dec -45, 0 near the zenith (Dec 5 to 20), -42 at +55; F52 the same; Catalina +-20. Sign and zero point are those of atmospheric refraction between asteroids and reference stars of other colour.
  2. Right ascension: a term in cos(RA), -158 mas LINEAR, -174 Haleakala-NEAT/644 1995-2003, -154 (699), Catalina -37 before 2020 and -2 after, ATLAS -20 (2015-2020) and -45 to -63 (2020-2027), Pan-STARRS 0.
     Suspected cause: proper motions of the reference stars not applied; their mean is the reflex of the Sun's motion, which goes as cos(RA) and grows with time. Not proven yet.
- `sbtest.py`, odd-numbered asteroids (independent, 20,015 non-family): held-out chi2 gain of the smooth pattern 453 before, -4 after; projection on the old pattern 0.76 +- 0.03 before, 0.20 +- 0.03 after. So about three quarters is gone at least;
  the force model is not the cause of the main part. Final numbers when all bins are applied.

### 2026-12-23 00:35 Cause found: star proper motions left out by ATLAS (now) and Catalina with UCAC4 (2013 to 2017), plus refraction in Pan-STARRS
- `pmtest.py` predicts the position error over the sky from the mean proper motion of Gaia stars (G 13 to 17, 768 cells) times the time since the catalogue epoch, and fits one factor k (1 = proper motions missing, 0 = applied).
  ATLAS north 0.92, ATLAS south 0.95, Catalina with UCAC4 0.85 (G96) and 0.90 (703), LINEAR with USNO-A2 0.80 after the Eggl correction (epoch 1980 assumed), ZTF 0.50, PTF 0.71; Catalina with Gaia DR2 0.06 and -0.07, Pan-STARRS -0.01 to 0.03.
  RA and Dec agree separately for ATLAS (0.94, 0.79) and Catalina UCAC4 (0.84, 0.92). Formal errors 0.01 to 0.02; the true error is larger because the mean field stands in for the stars really used.
- ATLAS cos(RA) amplitude year by year: -16 mas (2018.8), -32 (2020.0), -36, -44, -46 (2022.9), -58, -57, -67 (2025.9). It grows by about 5 to 7 mas per year and still does.
- Residual table: `data/solarsystem/fam/resid.py` -> `data/solarsystem/sb/resid.npz` (1.95 million normal points of 8,370 odd asteroids).
- 00:45 `pmepoch.py`: date at which the star motion error vanishes. ATLAS north 2014.8 +- 0.2 (T05 2015.1, T08 2014.4 +- 0.3), ATLAS south 2014.6 +- 0.6; catalogue epoch 2015.5; growth 0.83 to 0.87 of the full star motion per year. This is the finger print
  of stars taken at their catalogue positions. DECam (all catalogues) 2013.4 +- 0.4, growth 0.93 (new, only 3,067 points). Catalina UCAC4: 13.6 to 14.7 years of motion missing at mean date 2015.7 (J2000 catalogue would give 15.7), but the growth with time is not measured
  well (0.66 +- 0.09 and -0.54 +- 0.18), so for Catalina only the amplitude speaks. ATLAS with DR1 (2018) is odd (growth -0.94 +- 0.36, one year of data). ATLAS with 2MASS (2015 to 2017) follows no simple law.
- `bennu.py` (Bennu is not in Gaia DR4 and was not in my MPC extract; 603 positions fetched from the MPC API, start orbit from Horizons, start A2 = 0): ground CCD positions alone, no radar, no spacecraft:
  A2 = -0.400 +- 0.065 as reported, -0.411 +- 0.065 corrected; OSIRIS-REx value -0.461 (1e-13 au/d2). Agreement at 0.9 and 0.8 sigma. The correction does no harm, but Bennu has hardly any data from the affected surveys, so it mainly validates the pipeline.

### 2026-12-23 00:50 Coordinator changed the priority: star motions missing in ATLAS positions is now the main goal, before the family clocks
- Both earlier nodes are listed as checked and pushed (14e94a9). The coordinator runs an own check (programs/solarsystem/coordinator_review/atlas_pm.py): I do not read or copy it, so that the two stay independent.
- To answer with data: (1) free catalogue epoch, factor, RA and Dec apart, by station and catalogue label, dates of change; (2) stars weighted as ATLAS uses them, fields where the mean star motion is not the solar reflex;
  (3) negative controls on the same asteroids and nights; (4) consequences: map of false A2 against the real force at 1, 5, 10 km, near-Earth asteroids with short arcs led by ATLAS, JPL A2 values that move by more than 1 sigma, 3I/ATLAS;
  (5) gain in scatter, recipe (formula and table); (6) prior art in depth. The Pan-STARRS declination part goes in only if red and blue asteroid types differ with the sign the atmosphere demands.
- Wording rule: size is a fact, cause is inferred, survey has not confirmed, no accusation. Slug: asteroid-positions-miss-star-motions.
- 01:00 (elapsed work, clock 00:41) Results on the ATLAS error, all from 8,370 odd-numbered asteroids (`atlas.py`, `pairs.py`, `gain.py`; star motions = Gaia DR3 cell means, G 13 to 17):
  - Free epoch, all ATLAS with label V: factor 0.875 +- 0.016, zero date 2015.00 +- 0.16; RA 2014.92 +- 0.17, Dec 2016.44 +- 0.35; T05 2015.14, T08 2014.41, M22 2013.3 +- 1.3, W68 2015.5 +- 0.6. No date after the change to DR2 returns to zero. Before 2018 (labels L, U) no simple law.
  - Same asteroid, same day (orbit cancels): ATLAS minus Pan-STARRS 0.89 +- 0.02, ATLAS minus Catalina (DR2) 0.80 +- 0.02; Catalina UCAC4 minus Pan-STARRS 0.95 +- 0.04 (G96) and 1.01 +- 0.07 (703);
    nulls: Catalina (DR2) minus Pan-STARRS 0.07 +- 0.02, T05 minus T08 -0.04 +- 0.03, north minus south -0.02 +- 0.03. Dec part of ATLAS is lower (0.55 +- 0.06), not explained yet. ZTF is irregular, no control.
  - Scatter of ATLAS season means in RA: 49, 60, 74 mas (2018 to 21, 21 to 24, 24 to 27) before, 38, 39, 42 mas after: the growth disappears. The same "correction" makes Catalina and Pan-STARRS worse (17 to 54 mas).
  - Tonry et al. 2018 (PASP, arXiv 1802.00879): "Using Gaia astrometry, there should be negligible systematic error in the positions". Refcat2 (1809.09157) lists star places at epoch 2015.5 with proper motions in separate columns, so the fix is one line of code.
- Total offsets (`constoff.py`, `total.py`, `pairepoch.py`): the constant ATLAS offsets, measured before I knew the cause and removed from all tests above, are what unmoved stars predict, with no free number:
  T05 Dec +39, +48, +60 mas (2020.5, 2023.7, 2025.6), predicted +32, +50, +61; T08 +36, +51, +59 against +32, +51, +62; M22 +51, +59 against +54, +63; W68 +49, +53 against +52, +61; RA offsets agree within 7 mas. Controls: G96 +13, +3, +10; F51 +18, +21, +21 in Dec.
  With no free constant k(2015.5) = 0.993 +- 0.004 (RA 0.967, Dec 1.013). The free growth is only 0.79 +- 0.01 in the orbit residuals, because after 2020 the orbits themselves lean on ATLAS and absorb part of the drift.
  Orbit-free (ATLAS minus Pan-STARRS within 2 days, one constant per station): factor 0.844 +- 0.036, zero date 2015.17 +- 0.32 (RA 0.889 +- 0.052, 2015.34 +- 0.42); minus Catalina 0.938 +- 0.044, 2016.30 +- 0.32. Null G96 minus F52: -0.09 +- 0.04, but -0.36 +- 0.06 in Dec, so the controls carry Dec trends of their own.
- PRIOR ART: github.com/Castle639/3i-station-sigmas (Oct 2026, README, station statistics for 3I/ATLAS from numbered asteroids against JPL orbits): "The ATLAS units (W68, T05, R17, M22, T08) carry +0.04 to +0.06 arcsec in both coordinates ... No cause is named."
  So the mean offset was seen before; cite it. Not found so far: the cause, the growth with time, the sky pattern, a correction, the consequences. No paper found by three extended searches. Veres et al. 2017 gives no weight for ATLAS (other stations with catalogue: 1.0 arcsec).
  Texts in data/solarsystem/lit (not tracked).

### 2026-12-23 00:50 (clock) Correction applied to all 20 bins (`sbtest.py`)
- Odd-numbered non-family asteroids (independent, 65,982): held-out chi2 gain of the smooth false A2 pattern 2025 before, 555 after; pattern rms 69 -> 40e-16; projection on the old pattern 0.883 +- 0.019 -> 0.226 +- 0.018; mean A2 -10.2 +- 1.4 -> 2.3 +- 1.3e-16; error scale 1.151 -> 1.078.
  So with full statistics about a quarter of the pattern remains (the 12-bin number -4 was too optimistic). Cause of the rest unknown: 5-year epoch bins cannot follow an error that grows every year, so a model with the star motions in it is the next version.
- `response.py`: independent orbit code (MPC positions, Horizons start, DE440, finite differences) for the consequences on near-Earth asteroids; reproduces JPL orbits to 0.17 to 0.3 arcsec median without any fit. Fetching runs detached (`fetchneo.py`, log data/solarsystem/pm/fetch.log).
- Coordinator's independent check (own code, 18 asteroids, JPL Horizons orbits, epoch fixed): ATLAS Gaia2 0.97 +- 0.02, Catalina Gaia2 0.07 +- 0.06, Pan-STARRS Gaia3E 0.05 +- 0.04; with label Gaia1 ATLAS 1.62 +- 0.20, ZTF 1.09 +- 0.21, Pan-STARRS 0.59 +- 0.09. To be cited in the node when final.
- Star choice (`starw.py`): best fit with stars of G 14 to 16 (factor 0.88), 0.93 for G 15 to 17, 1.02 for G 17 to 19. Fine structure of the star field: ATLAS 0.46 +- 0.05, Catalina UCAC4 0.98 +- 0.08, nulls -0.32 and +0.37: weak test. |b| 0 to 90: factor 0.72 to 0.89 while the star motion triples.
- Scan of all stations (`who.py`, `p07.py`): also P07 (label V: 20 years missing in 2020.6, 24 in 2026.1, stars at J2000), D29 (label q, 14 to 19 years until 2020.5, -1.7 in 2021.3), J43 (q, u), DECam with label X (18 years at 2024.5), PTF label N. ZTF label U grows 0.6 per year from about 2015 to 2016. Rubin X05 clean (0.05 +- 0.01).
- `recipe.py`: offset = -0.93 mu (t - T0), table `data/solarsystem/pm/starfield.npy`. `contrib.py`: exact linear share of each survey in the false A2 (rerun with station-matched labels).

### 2026-12-23 01:00 (clock) Contributions, plan of two nodes, coordinator's independent result
- `contrib.py` (32,383 asteroids, exact linear response, fits with Gaia): share of the smooth false A2 pattern: Pan-STARRS Dec 0.23, RA 0.08, LINEAR RA 0.17, other RA 0.24, all offsets 0.71 (0.3 unexplained); star motions of ATLAS 0.002, all affected stations 0.007.
  So the missing star motions do NOT make the smooth pattern. They give each asteroid its own false A2: rms 24e-16 au/d2 (ATLAS), 36e-16 (all), median 12 and 20e-16, on average negative and largest for bright bodies (-40 to -49e-16 for H < 14; real force at 5 km about 23e-16). `falsemap.py`.
- `ulabel.py`, label Gaia1 as reported / after the Eggl table: ZTF 1.08 / 0.59, ATLAS 1.15 / 0.68, Catalina 1.05 / 0.60, Pan-STARRS 0.44 / -0.02.
- Coordinator's independent test (60 asteroids, JPL orbits; coordinator_review/atlas_pm_result.txt): ATLAS Gaia2 1.01 +- 0.02, Catalina Gaia2 0.10 +- 0.04, Pan-STARRS Gaia3E 0.03 +- 0.03, ZTF Gaia1 1.28 +- 0.09. Difference to my 0.88 to 0.93 is the honest systematic error, about 0.1.
- PLAN: node A `asteroid-positions-miss-star-motions` first (size, growth, recipe, consequences, clean check). B (smooth pattern) only if it changes a published conclusion, else a paragraph in the census node. Then the family clocks.
- Running: `fetchneo.py` (pm/fetch.log), `a2cons.py run 0 1` (pm/a2cons.log), node verify.py on 40 asteroids (pm/verify.log). To do: `neo.py run 0 1`, `longarc.py list; run; read`, `contrib.py nogaia 0 1 12`, `a2cons.py read`, `a2cons.py 3i A1 A2 A3`.

### 2026-12-23 01:15 Independent check of the node passes on 40 random asteroids (JPL orbits, no pipeline)
- verify.py (87,160 positions, 829 s): ATLAS Gaia2 k 0.96 +- 0.02 (RA 0.97, Dec 0.85 +- 0.04), Catalina Gaia2 0.04 +- 0.04, Pan-STARRS Gaia3E 0.03 +- 0.03, Catalina UCAC4 0.90 +- 0.06, P07 Gaia2 2.46 +- 0.11 (more than 1 because the epoch is not 2015.5 but near 2000),
  Gaia1: ATLAS 1.44 +- 0.16, Catalina 1.45 +- 0.26, ZTF 1.22 +- 0.11, Pan-STARRS 0.44 +- 0.04. Free date for ATLAS 2014.1 +- 0.5, growth 0.83 +- 0.05. Mean Dec offset +31, +39, +42, +57, +61 mas, expected +25, +37, +46, +61, +68.
  Season scatter in RA 56 -> 40, 57 -> 32, 84 -> 39 mas.
- 3I/ATLAS (`a2cons.py 3i`, r^-2 law, no delay): 641 of 8,393 positions are affected; correction moves A1 by 0.8 to 1.8, A2 by 0.1 to 0.2, A3 by 0.2 to 0.9 (1e-10 au/d2) against JPL errors of 48, 20, 17: 0.05 sigma at most. No effect.
- chainE.sh: runs neo.py after a2cons, then longarc.py list and run after the fetch.

### 2026-12-23 01:25 New parallel goal (coordinator): risk objects with Gaia DR4, above all (29075) 1950 DA (2880)
- Order: list of risk and mission objects with DR4 transits; prior art; forecast of A2 and the 2880 position with and without DR4, radar included (own delay and Doppler model, test on Bennu or another object); fit only if the forecast shows a clear gain, and an impact
  probability only if JPL's own number is reproduced first by the same code without the new data. Text rule: unofficial, with uncertainty, next to JPL's, no alarm. Node A stays first.

### 2026-12-23 02:05 Risk objects with DR4: goal closed at step 1, 1950 DA is not in DR4 (`risk.py`)
- gaiadr4.sso_source (436,551 rows, complete copy) has no entry for (29075) 1950 DA, by number or name. Gaia did observe it: 58 positions, August to December 2014, in the Focused Product Release (54 in DR3), already used by Fuentes-Munoz et al. 2024 (AJ 167, 290):
  they shrank the 2880 uncertainty by 30% (zeta 23.0 +- 11.6 -> 9.8 +- 8.0 million km) and got 3.8e-4. JPL today 3.307e-4. DR4 adds nothing for it. Star motion correction (147 affected positions): A2 moves by 0.05 of JPL's error or less for all three weights. No forecast, no fit, no probability of our own.
- Numbered JPL Sentry objects: 101955, 29075, 367943, 443104; only Bennu has DR4 data (30 observations, 4 transits, 2018-06-16 and 17, no DPAC orbit). ESA list: none. CORRECTION of the 00:45 entry: Bennu IS in DR4. My ground-only fit of Bennu did not use it.
- TRAP: seven more risk objects appear in DR4 by designation (2006 CM10, 2014 YN, 2015 EO, 2013 XU21, 2010 GH7, 2014 HJ197, 2016 TG94). All seven look like wrong identifications: JPL predicts them at magnitude 24 to 32 in six cases (Gaia's limit is near 21),
  and 2014 YN is 0.6 to 1.3 deg away from a prediction good to 12 arcsec. Do not use them to improve an orbit.
- Missions: with DR4 data Ryugu 91 observations, Didymos 8, Itokawa 7, Phaethon 444, Eros 329, Toutatis 52, Nereus 11; without: Apophis, Kamooalewa, Torifune (2001 CC21), 2009 FD, 2001 FO32, Golevka. 250 numbered asteroids that come within 0.05 au before 2200 have DR4 data (`programs/solarsystem/data/close_approachers_dr4.csv`).

### 2026-12-23 02:05 Consequences for published A2 values (`a2cons.py`, `a2read.py`)
- 636 JPL A2 objects, 476 with affected positions. Where my error is within twice JPL's (326 to 337 objects): shift above 1 JPL sigma in 0, 0, 3 objects for an ATLAS weight of 1.0, 0.5, 0.25 arcsec; median 0.03, 0.04, 0.06 sigma. The three: 11398 (2.0), 1865 Cerberus (1.6), 85953 (1.4).
  The other solutions rest on radar or Gaia data that the MPC format I used does not contain; my fit cannot judge them.
- False A2 without Gaia data (`contrib.py nogaia`, 16,567 asteroids): weighted rms 23e-16 from ATLAS, 44e-16 from all affected stations. My guess that it would be larger than with Gaia (24, 36) was wrong for ATLAS.

### 2026-12-23 02:20 New parallel goal (coordinator): the unknown moving objects of DR4 (type 5, 1,957 sources) and wrong names (13,631 unnumbered designations). Node A stays first.
- 1 who are they (match against everything known today, control: about 200 hidden known asteroids, false match rate from shifted positions or dates); 2 rank what is left by rules written BEFORE looking; 3 was 2I or 1I in the field; 4 count and identify wrong names.
- Claim rule: one orbit fits all Gaia positions at the mas level AND predicts an independent detection not used in the fit. Nothing is submitted anywhere.

### 2026-12-23 04:51 Resumed after a break; first read of the near-Earth runs found a numerical fault
- neo.py, longarc.py, chainE.sh all finished. But for the risk list the median shift of the whole orbit came out as exactly 0.000 for two weights: normal equations of short arcs are too ill-conditioned and gave negative chi2, cut to 0. Those numbers are NOT to be used. Fix: singular value decomposition of the weighted design (`response.shift`). Rerun.
- Matcher (`unk_match.py`) runs: 1.6 million orbits against 341 control targets in 446 s. Control not yet evaluated. unk_get.py stopped or finished near source 12,000 of 13,637 unnumbered (to be checked).

### 2026-12-23 04:52 Unknown DR4 objects: control passed, rules fixed before the look
- First description (`unk_look.py`; seen at 02:10, before these rules): 1,957 sources, 720 with a single transit, longest span 5.75 d, G 18.7 to 20.7, elongation 44 to 136 deg, rate 6.9 to 106 arcsec/h, 562 at ecliptic latitude above 40 deg.
  The long ones (296, 152, 133, 95 observations) are nothing special in kind: 40, 23, 17, 11 nearly consecutive transits near the turning points of the scan (elongation 134 to 136 deg), rates 22 to 38 arcsec/h as in the main belt.
- Prior art: DPAC (arXiv 2612.04628) says most misses come from poor orbits whose ephemerides are off by arcseconds or more. In DR3 (Tanga et al. 2023) 712 of 1,320 were identified afterwards (567 asteroids). A Zenodo preprint of 2026 treats distant objects only.
- Matcher control (`unk_ctl.py`, `unk_ctleval.py`): 300 hidden numbered asteroids, 341 targets, all 341 recovered; separation median 6.6, 99% 38, max 46 arcsec (own integration error); predicted minus Gaia magnitude 0.15 (-0.30 to 0.48). Wrong objects within 60 arcsec: 0.10 per target.
- RULES. Identified: orbit of the MPC within 60 arcsec at the first and last transit, the two offsets equal within 3 arcsec (sources with two or more transits), predicted magnitude within 1.5. Orbits from short arcs (one opposition): up to 0.5 deg allowed, reported as a separate, weaker class,
  only with an offset change below 5% of the motion. False match rate: same directions, dates moved by 7 and 20 days with the spacecraft positions of those dates.
- RANKING of the rest: score 1 point each for (a) no bound orbit with 1.6 < a < 5.5 au, e < 0.5 fits position and rate (scan over distance and radial velocity), (b) absolute ecliptic latitude above 40 deg AND not reproduced by (a), (c) elongation below 60 deg and a solution inside 1.05 au,
  (d) rate below 3 arcsec/h (distant), (e) only hyperbolic solutions, (f) solution co-orbital with the Earth (a 0.98 to 1.02, e < 0.2) preferred by (a) failing. High latitude alone is not strange: Gaia looks there and Hungarias, Phocaeas and Pallas-like orbits live there.
  At least 2 transits are required, single transits are listed but not ranked.

- 04:58 CORRECTION of the 04:51 entry: the zeros were not a numerical fault. The stable method gave the same zeros. Cause: my station positions ignored precession (0.36 deg by 2025, about 40 km); for objects near the Earth that shifts predictions by several arcsec, so my 4 sigma cut
  removed the ATLAS positions themselves. Fixed with erfa (GST and precession-nutation) in `response.topo`. All three runs (neo, longarc, a2cons) are repeated; the earlier A2 counts (0, 0, 3 of 326 to 337) must be confirmed.
- The four longest unidentified DR4 sources (`unk_four.py`): 2017-09-30 (40 transits, 5.75 d, 30 arcsec/h, G 20.12), 2017-03-09 (23, 4.25 d, 38 arcsec/h, G 20.25), 2017-04-06 (17, 2.33 d, 25 arcsec/h, no G), 2019-09-09 (11, 2.00 d, 22 arcsec/h, G 20.14).
  Smooth motion, steady magnitude (0.05), more than 37 deg from every planet, no star brighter than G 5 within 1 deg: real moving bodies with main belt or Phocaea-like rates, not satellites, stars or artefacts.

### 2026-12-23 05:05 Unknown DR4 objects: most of the 1,957 are not moving objects at all (first result, checks running)
- Identification with the rules of 04:52 (`unk_id.py type5`): class A (within 60 arcsec, offsets equal within 3 arcsec, magnitude within 1.5) 105 of 1,957 sources, 97 of the 1,237 with two or more transits, 1 ambiguous, V-G 0.18; class B (one-opposition orbits) 23. False rate from moved dates: running (shift7, shift20).
- NEW TEST, not in the 04:52 rules, thought of after seeing that the identified sources sit at elongation 133 deg and the others at 47 deg: `unk_vel.py` compares the along-scan speed inside one transit (40 s, 9 CCDs) with the displacement between the first two transits.
  Control, known asteroids: 102 of 108 pairs agree within 3 arcsec/h in both transits. Identified sources: 90 of 97. Unidentified: 86 of 1,021. The 935 others have speeds near ZERO inside each transit (median 1.2 arcsec/h; known asteroids 8.9): two detections of things that stand still, linked by mistake.
  They lie at low galactic latitude (median |b| 14.5 deg) and mostly in the first year of the mission. Single transits: median speed 1.9 arcsec/h, so most of them stand still too.
- Being checked: `unk_star.py`, are there Gaia DR4 stars at those positions, against positions moved by 8 arcsec.
- FAULT found: the first 25 entries of a2c0.json come from the run with the wrong station positions. They are removed and recomputed when chainF ends.
- For about two minutes four of my jobs ran at once (limit three). The star check was stopped; it restarts when chainF ends.

### 2026-12-23 05:23 Node A written, clean check running; corrected consequences (station fault fixed, all numbers of 02:05 and 02:2x replaced)
- Shift caused by the star motions, ATLAS weight 1.0 / 0.5 / 0.25 arcsec. Risk list: 222 of 1,484 objects affected, along the least known direction max 0.16 / 0.26 / 0.51 sigma, all six elements max 0.53 / 0.79 / 1.66.
  Objects with coming approaches (267): six elements max 1.9 / 5.1 / 11.4 sigma, above 1: 2 / 19 / 112 (best-known orbits, tiny formal errors). Approach distance where own error is below twice JPL's (184 to 189 approaches): median 0.02 / 0.04 / 0.08, max 0.54 / 0.65 / 1.35 of JPL's error, above 1: 0 / 0 / 2.
  Exception (242450) in 2029 at 7 million km: 13 km against own error 9 km (JPL 0.3 km). Published A2: 329 to 341 comparable, above 1 sigma 0 / 0 / 3 (11398, 1865, 85953). Long arcs: 0 of 500 with ATLAS above half of the positions and no radar or Gaia (95% limit 13 of 2,219).
- `content.md`, `node.json`, figure done; `bin/cleanverify asteroid-positions-miss-star-motions` started 05:23.

### 2026-12-23 05:27 Unknown DR4 objects: two thirds are stars, 175 are real movers, 62 of these are not in the MPC catalogue
- False match rate with dates moved by 7 days: 0 of 1,237 sources with two or more transits, 3 of 1,957 in total. So the 105 identifications are safe.
- `unk_star.py`: a Gaia DR4 star lies within 0.5 arcsec of 98.3% of the transits without inside motion (1,679), against 1.5% at positions moved by 8 arcsec. Census (`unk_sum.py`, census.csv; 91 sources have no transit with three CCD positions and are not judged):
  1,274 sources: every transit on a star that stands still; 270: at least one transit on a star and the motions disagree; 175: real movers, motion inside the transit = motion between transits; 58 single transits that move and have no star; 50 single without star and motion; 38 unclear; 1 star near but motion agrees.
- Of the 175 real movers 90 are class A, 23 class B (one-opposition orbits), 62 have no match among 1.6 million orbits.
- Ranging (`unk_orb.py`, checked on 40 known asteroids) and free fits (`unk_fit.py`): nearly all 62 allow normal main belt orbits. Special ones:
  -4164632357 (2017-04-06, 17 transits, no magnitude): a 3.005 +- 0.03, e 0.823 +- 0.002, i 4.244 +- 0.004, q 0.5325 +- 0.001, r 1.72. These are the elements of comet 45P/Honda-Mrkos-Pajdusakova (perihelion 2016-12-31); to be confirmed with JPL positions.
  -4160833562 and -4158277800 are one object: joint fit over 4.83 d, chi2 109 for 234 degrees of freedom, a 2.553 +- 0.002, e 0.281, i 11.42. -4160252528 (23 transits, 4.25 d): a 2.431 +- 0.001, e 0.254, i 22.75. -4157684062: every orbit has q near 1.0 (near-Earth or Mars crosser), 3 transits.
- NEXT: comets with JPL positions, irregular satellites, linking of all pairs, isolated tracklet file of the MPC (read only) for an independent detection; then the wrong names (match running, matchu.log).

### 2026-12-23 05:37 Node A finished: `nodes/asteroid-positions-miss-star-motions`, `bin/cleanverify` exit 0 (all 6 tests, 629 s)

### 2026-12-23 05:37 Unknown DR4 objects: four are comets, some have tracklets in the MPC isolated tracklet file
- `unk_comet.py` (4,099 comets of JPL, rough two-body search within 4 deg, then exact JPL positions seen from Gaia): 45P/Honda-Mrkos-Pajdusakova (-4164632357, 0.39 arcsec), 315P/LONEOS (-4161343285, 0.40), 96P/Machholz (-4172281477, 0.11), P/2017 TW13 Lemmon (-4171251926, 0.25). So 58 real movers stay unmatched.
  Three sources within 1 deg of Saturn are not its outer moons Phoebe, Albiorix, Siarnaq, Paaliaq, Tarvos, Ijiraq, Ymir, Kiviuq, Erriapus, Mundilfari, Skathi; two of them are matched to known asteroids.
- `unk_itf.py` (file itf.txt.gz of 2026-12-23, read only; 987,273 tracklets of 2014 to 2020): tracklets within 12 days on the path predicted from the Gaia orbit alone, rate within 4 arcsec between first and last position. For the well determined orbits (limit 20 arcsec):
  -4159412197 with ZJ9DEE5 (G96, +6.73 d, 0.2 arcsec), -4164401278 with C1CY7C2 (G96, -7.37 d, 1.8), -4159179792 with C15X2D2 (G96, -4.29 d, 3.1). For weaker orbits: -4163210692 with P10HVTu (F51), -4158481698 with C14F5P2 and C15X2D2 (G96). One source (-4172291197) has a limit of 3 deg and only chance hits.
  C15X2D2 lies on the path of two Gaia sources: they are probably one object. "sep" is the smallest over the sampled orbits, so the honest error comes from the joint fits and from a run with shifted dates. NEXT.

### 2026-12-23 05:38 Orders of the coordinator: node A accepted and pushed; the unknown objects are the main goal
- Node C (census + real movers), points: 1 census with verdict per source, control on known asteroids AND known still sources, what DPAC (2612.04628) warns about, cause; 2 the 58 movers: joint fits with isolated tracklets, for each link free parameters against new data, false link rate with shifted dates and shifted sky,
  prediction of a THIRD detection not used in the fit; list of new orbits, name nothing, submit nothing; 3 how good is an orbit from Gaia alone over 2 to 6 days, tested on known asteroids with the same coverage; 5 strange ones by the frozen score (-4157684062 and all with 2 or more).
- Node D: wrong names among the 13,631 unnumbered designations, only if the number is large; start with sources that do not move inside a transit or sit on a star.
- Tools: `unk_link.py grow ID[,ID]` (joint orbit, full perturbations, grows the arc through the tracklet file and the other Gaia movers), `unk_itf.py parse` now covers 2002 to 2026.

### 2026-12-23 05:53 Unknown DR4 objects: seven asteroids linked through the isolated tracklet file, all with arcs of 5 to 17 years
- Method: Gaia track -> joint fit with full perturbations -> every tracklet inside the predicted ellipse (4 sigma) is tried -> repeated with growing windows (`unk_link.py`, `unk_batch.py`); short arcs by ranging (`unk_weak.py`); wide ellipses only if the improved orbit then finds a further tracklet inside a narrow ellipse (`unk_deep.py`).
- A -4160252528 + -4158942881 (two Gaia tracks): P10zsGz, P10ANan (F51), UB3ED30 (703), P105KWs (F51), C9WJJW2 (G96); arc 10.8 yr; a 2.4323, e 0.2544, i 22.76. The last tracklet was predicted 6.7 yr ahead inside 15.4 x 0.5 arcsec and missed by 10.5 and 0.1.
- B -4156977495 + -4159022555: P10IFzh, P10HLYj (F51), CA09PZ2, VVB7DD0 (G96); arc 9.1 yr; a 2.6012, e 0.2154, i 16.92.
- C -4172291197 (one pair of transits only): P10IC6i, P11OTYN (F51), P20K8Pf, P21udFg (F52); arc 5.4 yr; a 2.6992, e 0.3739, i 9.96.
- D -4159179792 + -4158481698: C15X2D2, C14F5P2, CF9A7K2, 9Y8C579 (G96); arc 17.0 yr; a 2.2433, e 0.2976, i 21.91.
- E -4164401278: C1CY7C2, C14E392, WYA3698, WX9DEF3 (G96), P21GwkP (F52); arc 7.5 yr; a 2.6480, e 0.2815, i 14.94.
- F -4159412197: ZJ9DEE5, TXACDAE, UABFEC4, C6ZD0C2 (G96), OGS4899 (J04); arc 9.1 yr; a 2.7560, e 0.3781, i 30.83.
- G -4158277800 + -4160833562: P116s24 (F51), MZJA510, MZAJa37 (N94); arc 5.4 yr; a 2.5535, e 0.2809, i 11.42.
- Orbit of none of A to F in MPCORB of today (nearest in a, e, i, node, perihelion: `unk_near.py`; 2024 WS42 tested against A, 90 deg away). To repeat with the final orbits.
- FAULT: in the first null run (link_-9) the observer of moved tracklets stayed at the old date, so every link failed for a wrong reason. Fixed; the null runs with -9, +7, +13, -17 d are being made (`chainH.sh`). No claim before they are read.

### 2026-12-23 06:02 Conditions of the coordinator before the node on unknown objects (order of work)
- 1 positive control: the 113 matched movers treated as unknown, their real ground observations mixed into the isolated tracklet file at its density, blind links with the same code and settings; recovered fraction, wrong links. 2 null: at least four date shifts, all 58 movers, all settings, count of false links of the same quality.
  3 leave one tracklet out, refit, predicted ellipse against measured place; ZTF: predicted places and magnitudes written before looking (`data/solarsystem/unk/ztf_predictions.csv`), hits and misses with image depth. 4 one H per object. 5 newest catalogue, tracklet file and announced identifications on the last day.
- Then: how many real unknown asteroids are in DR4, how many bright ones the ground surveys still miss, in which orbits. Wrong names: a table in the same node if fewer than about 50 survive. Submit nothing.
- Counts of the linked objects: 7 objects, 11 Gaia tracks, 30 tracklets (my message to the coordinator said 10 and 28: wrong).

### 2026-12-23 06:14 Null runs of the linker, first image check
- `unk_batch.py` (58 movers, observer at the moved date), tracklets moved by -9, +7, +13, -17 days: 0 links in all four runs, against 14 tracklets in 6 Gaia tracks with the true dates. Still to come: the same shifts for `unk_weak.py` (running) and `unk_deep.py`.
- ZTF, object D (never fitted; places and magnitudes written before, `ztf_predictions.csv` 06:02): 14 images of 2019, expected G 20.5, depth 19.7 to 21.1 (5 sigma): signal at the predicted place in all 14, 2.2 to 12 sigma, median 4.3. Images of the other objects running.
  Stars in the ring of comparison places spoil the single-image null; the test will be a stack that moves with the object, against stacks at shifted places.
- Written: `unk_poscon.py` (113 known movers as unknowns, their real ground tracklets hidden in the file), `unk_H.py` (one H per object), `unk_gaiaonly.py` (orbits from Gaia alone, known asteroids), `unk_namehz.py` (names against JPL).

### 2026-12-23 06:43 Names: 383 of 13,631 unnumbered designations are wrong; 56 "asteroids" are moons of planets
- `unk_names.py read`, `unk_namehz.py run|read` (JPL place, error and magnitude of 604 names that did not fit; control: 60 names that fit agree with JPL to 0.24 arcsec median, 0.97 max), `unk_moons.py`, `unk_wrong.py` -> `wrong_names.csv`.
- 13,027 names fit. Of the other 604: 310 sources lie within 5 arcsec of ANOTHER known asteroid (JPL place) while the named one is elsewhere; in 134 of these the named one is excluded by itself (more than 10 sigma off or 2 mag too faint), in the others its orbit is only too poor to say.
  None of 308 pairs has similar orbits, so they are not one body with two names. 56 sources lie within 1 arcsec of a moon: Iapetus 6, Phoebe 6, Helene 5, Lysithea 5, Hyperion 4, Sinope 4, Titan 2, Triton 2, Io 1 and others.
  17 more: named object excluded, owner unknown. The remaining 221: the named object is off only because its orbit is poor; name not disproved.
- The JPL risk object 2014 HJ197 in DR4 is Jupiter's moon Himalia. 2013 UJ9 is Iapetus, 2008 US347 (72 observations, G 10.4) is Tethys. 4,763 observations carry a wrong name; 43 sources have more than 20.
- PLAN: the number is large, so it becomes node D, separate from node C.

### Same time: checks of the linked asteroids
- Null: `unk_batch.py` 4 shifts, `unk_weak.py` 3 shifts, `unk_deep.py` 5 shifts: not one false link of two tracklets. Positive control running (`poscon_0.json`; first 36 movers: 22 right tracklets, 0 wrong).
- ZTF moving stacks (`unk_stack.py`, never fitted): D 14 images 11.8 sigma, E 14 images 9.0, F 15 images 11.5, all within 0.7 arcsec of the prediction; every single image has positive signal (44 of 44). B: no images found; A, G: too faint or too far south; C to come.
- H from Gaia and tracklets agree within 0.1 to 0.35 mag for A to F. G is the exception: Gaia 17.8, N94 tracklets 16.4 and 16.6, F51 17.4. Station N94 must be checked for a zero point error before G is trusted.

### 2026-12-23 06:45 Prior art for nodes C and D (read today)
- DR4 documentation 12.2.5 "Unmatched objects": search without position match, on the along-scan motion given by the first processing (IDT), only data after 2016-12-01; 5,727 transits in 2,542 groups; "about 84% ... only two consecutive transits, the less reliable group with a significant proportion of spurious pairing"; with four or more transits
  "it is obvious that a real moving source has been found". The bundle of 40 transits is identified there with 2023 XK (our match: 2023 XK36). So DPAC announces false pairs but gives no number and no list. OUR numbers are new: two thirds sit on still stars. CORRECTION: the early ones are of December 2016 to autumn 2017, the first year of this SEARCH, not of the mission.
- Documentation 12.3 "object identification": match by position and orbit error only, "no magnitude-based criterion was used in Gaia DR4"; if several fit, the smallest normalised distance wins. That explains the wrong names (a poor orbit has a wide window). Validation paper 2612.02792: warns only of renamed or merged designations. Validation 19.13.1: moons and comets inspected, wrong asteroid names not mentioned.
  Known issues page (2 December): only Eros twice and phase angle in radians. DR4 lists 38 moons on purpose (type 2); our 56 are type 3 (asteroid) rows. No magnitude check, no list of wrong names found anywhere.
- A public repository (guillochon/Gaia_DR4_TNO_search, 2026-12-03) links slow movers beyond 30 au in the on-board detections: one new object. It does not treat main belt objects or sso_source type 5. The on-board detections (OnboardDetectionAfXp, bulk only) could confirm A, B, C, G at other dates.

### 2026-12-23 07:04 Controls for names; leave-one-out; what the 58 are
- Names, control (`unk_nctl.py`): 2,000 random numbered asteroids: 0 wrong names. 3,000 sources moved by 3 arcmin along their motion: 0 times another asteroid fits.
- Leave one tracklet out (`unk_deep.py loo`, loo.csv): 30 of 30 tracklets lie where the rest predicts them (chi2 of place at most 8.1 for 2 numbers); across the motion within 1 arcsec, along it as the ellipse says, also 3.8 to 9.8 yr away from the Gaia run (for example C9WJJW2: 2,438 d, ellipse 13.7 x 0.4 arcsec, missed by 9.3 and 0.9).
- Object G: station N94 reports faint asteroids 0.5 and 0.8 mag too bright in the two known cases I could compare (`unk_n94.py`), so its 1.2 to 1.4 mag excess is explained in part only. Grade: probable, not confirmed.
- Positive control so far (84 of 113 known movers): 18 objects linked, 808 right tracklets, 1 not on the list of its asteroid: P10Ck2q on 2023 XK36, 5 arcsec from the prediction, so probably a new tracklet of it and not an error. No Gaia run shorter than 0.3 d can be linked with these settings (0 of 47), 14 of 42 above 0.45 d; the 58 behave alike.
- The 58 and the 113 matched ones do not differ in brightness, declination, latitude, rate or date (all p above 0.09). Median G 20.45, H of the known ones 16.7 to 18.8; e 0.22 to 0.40, i 11 to 30 deg (10 to 90%): bodies near perihelion on inclined, eccentric orbits, two thirds south of -30 deg.
  After linking, the 58 tracks are 54 objects at most.
- Frozen score: only -4157684062 reaches 2 (no main belt orbit; high latitude): 3 transits in 0.25 d, 2019-04, G 20.0, 67 arcsec/h, q 0.97 to 1.02, distance 0.05 to 0.21 au: a small near-Earth asteroid, no tracklet to link.

### 2026-12-23 09:53 Node D (wrong names): from 383 to 381, and what they are
- Two of the 383 are not wrong: 2016 FR14 and 1997 RN7 are older names of the numbered bodies that fit ((868690), (826930); `unk_alias.py`). 381 stay.
- All 189 transits of the 56 moon sources, not only the first, lie on a moon within 0.6 arcsec (`unk_moonall.py`; next moon at least 1.4 arcsec away). 20 sources mix several moons; 2024 WF32 = nine moons of Saturn in 28 transits.
- 20 sources are still stars: speed 0 inside the transit and a Gaia star within 0.2 arcsec (`unk_namestar.py`). 7 of them I had given to an asteroid by place alone (within 0.4 to 3.2 arcsec), so place alone is not enough.
- Final kinds (`unk_nametab.py`, table in the node folder): 301 another asteroid (287 with a second sign, 10 without a measurable speed, 4 where the speed does not fit), 56 moons, 20 stars, 4 owner unknown.
- The place improves from 0.26 to 0.17 arcsec (median) when the JPL times get the 19 s between TCB and TDB.
- 72% of the wrongly used names are objects seen in one opposition only, against 4% of all unnumbered names in DR4: the match used position and orbit error alone.
- Consequences: 6 of the names are on the JPL risk list (2006 CM10, 2010 GH7, 2013 XU21, 2014 HJ197, 2014 YN, 2015 EO); 13 published taxonomic classes and spectra under asteroid names are of planetary moons; no orbit in DR4 rests on them; no DR4 paper on disk uses one of the names.
- Star detections beyond the wrong names: of 3,871 slow transits (below 2 arcsec/h) of unnumbered sources (minor planets, moons, comets) 879 (22.7%) lie within 0.2 arcsec of a Gaia star, 0.12% at moved places: 857 of them under names that are right (580 sources, some moons and comets). To be used as a warning in the node.

### 2026-12-23 10:14 Node D written (nodes/gaia-dr4-wrong-asteroid-names), clean check running; checks for node C; the near-Earth track
- All 38 planetary moons that DR4 lists as moons are right (`unk_moonown.py`). DPAC matched against Astorb of 2025-01-15 (arXiv:2612.06191).
- Light bending by the Sun was missing in `unk_link.py` (4 to 10 mas). Now in; the seven orbits move by less than 0.3 sigma (shift chi2 at most 0.08 for 6 numbers), chi2 the same.
- The 30 tracklets of the seven objects are all still in the isolated file of today (08:27 UT). No similar orbit in MPCORB: the nearest catalogue orbits put their bodies 50 to 174 deg away from ours.
- Orbit from Gaia alone (`unk_gaiaonly.py`, 160 known asteroids, 40 per class): right orbit (a within 0.1 au and e within 0.05) for 0, 3, 5, 24 of 40 with spans of 0.2-0.6, 0.6-1.2, 1.2-2.5, 2.5-7 d. The formal errors are too small. (Without light bending; repeated now.)
- Positive control with short arcs (`unk_weak.py 0 12 ctl`): 95 tracks, 18 more linked (3 or more tracklets), all right.
- **-4157684062** (`unk_neo.py`, `unk_neolink.py`): every allowed orbit is near-Earth (Apollo or Amor, q 0.97 to 1.03, H 21.1 to 25.3, 30 to 200 m) and passes the Earth at 0.019 to 0.040 au between 13 April and 6 May 2019, at V 16 to 19 around 20 April. None of the 229 known passes within 0.1 au (10 April to 25 May 2019) is it (nearest 4.7 deg away: 2008 HS3, other motion). No DECam exposure of 11,247 covers it, no isolated tracklet of 71,892 lies on it. Until 20 April it was south of -40; full moon on 19 April. TESS sector 10 looked there: next try.

### 2026-12-23 10:37 Node D accepted. Node C: orders and the plan of the completeness test, written before the count
- Coordinator (after node D): node C gets the census as headline and the seven objects as proof. Wanted: (1) remove all that can fake an unmatched mover in the south (scanning law, false pairs near the Magellanic Clouds and the Galactic plane, still stars, moons, names, poorly known orbits), rate against distance from Clouds and plane; (2) control in time: predict how many objects designated after January 2025 must appear as unmatched, then count; (3) population missing per orbit class for H < 18, 20, 22, or only a limit; compare Granvik, NEOMOD, Rubin; (4) -4157684062: second detection in TESS sector 10, ATLAS, ASAS-SN, SkyMapper; predictions written first, null with moved tracks. Submit nothing to the MPC.
- First look (`unk_where.py`, G > 19.5, after 2016-12-01): unmatched transits per 100,000 transits of known asteroids by declination: below -60: 930; -60 to -45: 248; -45 to -30: 62; -30 to -15: 4.6; -15 to 0: 0.7; 0 to 30: 1.4; above 30: 14. By ecliptic latitude: below -30: 272 (23 sources), above +30: 88 (6 sources).
- Plan (`unk_eff.py`): step 1, numbered asteroids: predicted transits from the DR4 commanded scanning law against the DR4 rows gives the detection rate per transit as a function of predicted magnitude. Step 2, objects with a designation later than January 2025 and orbits over several oppositions, not in DR4 by name: predicted transits times that rate = expected number of objects with two or more transits within 1.2 d. Step 3: count those that are among the type 5 sources (class A and B). The ratio is the efficiency of the DPAC pairing; 58 divided by it is the number of still unknown objects that Gaia saw.

### 2026-12-23 10:52 TESS search for -4157684062: prediction written before looking
- Data: sector 10, camera 2, CCDs 1 to 3, 30-minute images of 2019-04-03 to 04-06 (576 files, public bucket). Search (`unk_tess.py`): 220,761 orbits along the valley of orbits allowed by the Gaia track (chi2 within 16 of the best, e < 0.98), seen from TESS (JPL place of the spacecraft), each image minus the median of its day, weighted by the inverse variance, matched to the image width of a star.
- Prediction: one orbit with T about 19.0 to 19.8 (G 20.04 on 3 April, V - T near 0.6, brighter by about 0.5 mag on 7 April), positive in both halves of the images (even and odd half hours). Best Gaia chi2 for distances of 0.06 to 0.2 au.
- Accepted only if S/N is above every maximum of at least 6 runs with the whole family moved by 0.5 to 2 deg, and both halves are above 4, and the same orbit is found again on 7 to 8 April or later, when it should be brighter. Sensitivity: synthetic bodies of T 19.0, 19.5, 20.0 put into the images.
- Detection rate of DR4 per predicted transit (`unk_effread.py`, 7,393 numbered asteroids, 313,012 predicted transits): 0.73 at V 19 to 19.75, 0.68 at 20.1, 0.59 at 20.4, 0.45 at 20.6, 0.16 at 20.9, 0.01 at 21.1; the same south of -45 deg (0.67) and north of -15 deg (0.72).
- Positive control completed (113 known movers treated as unknown, `unk_poscon.py`): 18 tracks linked, 808 right tracklets, 1 that is not on the list of its asteroid.

### 2026-12-23 11:12 Control in time: predicted and counted
- 118 objects designated after January 2025 with orbits over several oppositions come within reach of Gaia (V < 21) after 2016-12-01. Predicted detected transits (scanning law times detection rate): 141. Found among the unidentified sources: 42, all within 1 arcmin of the prediction (none at 6 to 6.7 arcmin). Predicted objects with a group of two or more transits: about 25. Found: 8. So the DPAC search found roughly one in three (`unk_eff.py new`, `unk_effnew2.py`; the real place of Gaia is needed, 4 arcmin otherwise). A few were already in DR4 under an old name.
- Bright ones it missed: 2026 HG2 (V 19.3), 2026 CO4 (19.6), 2025 FQ25 (19.9), all far south. The search needs pairs of transits close in time, so a missing object is no surprise.
- A TESS test run with a synthetic body of T 19.0 on the family moved by 0.7, 0.4 deg gives S/N 15 with two days of images; scatter of the S/N of 220,000 orbits 0.95, as expected for noise.

### 2026-12-23 11:17 Two of the 58 are a lost catalogue asteroid: 2018 VX3
- Test asked by the coordinator: is an unmatched mover a known asteroid with a poor orbit? `unk_oneopp.py` compares the 211,614 one-opposition orbits of MPCORB with the orbits Gaia allows. Two tracks (-4162401559, 2018-05; -4163320937, 2018-08) pointed at the same object, 2018 VX3 (observed 3 days in November 2018, catalogue a = 3.23, e = 0.55).
- Joint fit of both tracks with its 25 MPC observations: chi2 67 for 176, a = 2.7665 +- 0.0001, e = 0.4835, i = 15.076. The two Gaia tracks alone give the same orbit (2.7666). So 2018 VX3 is recovered, and the 58 unmatched tracks shrink to 56.
- Therefore all one-opposition objects must be tested with a wide net and joint fits: `unk_lost.py` (next).

### 2026-12-23 11:30 TESS: the near-Earth track is found again
- True family: S/N 12.7, both halves positive (8.6 and 9.4), T = 19.19 (predicted 19.0 to 19.8), at distance 0.1102 au and at the centre of the valley of orbits allowed by Gaia (0.0 of +-4 widths, not used as a condition). Orbit there: a 1.47, e 0.32, i 11.5, q 1.006.
- Nulls so far (whole family moved): offsets (-0.8, 0.5) deg: maximum 3.96; (0.5, -0.9): 4.41; (0.7, 0.4): 10.2. The last offset is along the line of the family itself, so it crosses the same body at another distance; it is not a clean null. More nulls run.
- Next: signal by day, stacked picture, positions, joint orbit, prediction for later dates, known asteroids at the place.
- `unk_lost.py`: 893 candidate pairs (one-opposition orbit and unmatched mover) and 1,771 control pairs with the node turned by 40 deg; MPC observations are being fetched, then joint fits.

### 2026-12-23 11:33 -4157684062: joint orbit from Gaia and TESS
- The TESS signal is there in each of five independent parts of 1.7 days (S/N 5.5, 3.6, 7.0, 8.1, 6.3), T 19.3 to 18.5, until the body leaves CCD 1 on day 1.8 (gap until day 3.8).
- Joint fit (`unk_tess3.py`; times corrected for the barycentric term of the header, 5.6 minutes): chi2 29 for 48; a 1.468 +- 0.002, e 0.314 +- 0.001, i 11.33 +- 0.05, q 1.0074 +- 0.0004: an Apollo of H 22.9 (56 to 159 m). No similar orbit in MPCORB.
- Predicted (`unk_neopred.py`): closest to the Earth 0.0241 +- 0.0001 au (9.4 lunar distances) on 2019-04-26, V 16.6; in the north after 27 April: 05-01 RA 291.8 Dec +10.3 V 18.1 (error 0.9 deg), 05-05 RA 302.3 Dec +24.1 V 19.3. Next: later TESS days, then ZTF images of 27 April to 9 May. Text rule: it did not come near an impact; it was simply not noticed.

### 2026-12-23 11:48 -4157684062 confirmed: found again on the next CCD and in the next TESS orbit
- The orbit from Gaia and days 0 to 1.8 predicted the place on CCD 2 for days 4 to 5: found 0.8 to 1.0 and 1.2 to 1.4 pixels away with S/N 5.5, 7.2, 8.2 (6 hours to half a day each). The refined orbit predicted days 8.9 to 10.4 (after the gap of the sector): found within 0.7 pixels with S/N 7.7, 5.4, 7.9, 8.3 (`unk_tess4.py`).
- Orbit of 10.5 days (best3.json): chi2 48 for 62; a 1.4712 +- 0.0001, e 0.3158 +- 0.0001, i 11.422 +- 0.002, node 216.68, w 19.78, q 1.0066 au. H 22.9: 56 to 160 m (albedo 0.4 to 0.05).
- Passed the Earth at 0.0239 au (9.3 lunar distances) on 2019-04-26 at V 16.6, one week after full moon, coming from declination -55 deg. No catalogue object, no isolated tracklet.
- Running: ZTF image list for 27 April to 19 May (`unk_neoztf.py`, place error 0.02 to 0.03 deg).

### 2026-12-23 11:49 New order: own node `unknown-near-earth-asteroid-2019` before the census
- Wanted by the coordinator: (1) at least 20 moved families, frames shuffled in time, days when the body was elsewhere; cutouts of detection, two predictions and nulls; known asteroids on the track; (2) positive control with a known asteroid from three Gaia-like points; (3) elements, H, size, closest approach, why missed per survey, light curve; (4) clones to 2126, minimum distance to the orbit of the Earth, next chance to see it (date, place, V, search area); (5) archive images 2014 to 2026 at V < 23, predictions first; (6) identity: all designated objects by propagation, artificial bodies (rocket stages, area to mass); (7) ADES style table, submit nothing. verify.py repeats the detection. Clean words: no alarm.

### 2026-12-23 11:58 ZTF prediction, written BEFORE any image was opened
- Orbit best3.json (Gaia plus TESS, 3 to 14 April 2019). Eleven ZTF images contain the place; useful are seven (30 s): days JD 2458605.944 r (RA 296.921 Dec 17.230 V 18.6), 2458605.998 g (297.053, 17.430), 2458606.875 r (299.349, 20.352, V 18.9), 2458606.976 g (299.567, 20.666), 2458607.888 r (301.613, 23.159, V 19.2), 2458608.951 g (303.654, 25.586, V 19.4), 2458608.977 r (303.694, 25.642). Table: `data/solarsystem/unk/neo/ztf_list.csv`.
- Error ellipse 76 to 55 arcsec by 10 to 8 arcsec (1 sigma), position angle 34 to 36 deg. Expected trail: 665 to 377 arcsec per hour, so 5.5 to 3.1 arcsec long in 30 s, in the direction of motion. If the object is real, a trail of the right length and direction must be inside the ellipse in most of the seven images, and the seven places must agree with one small change of the orbit. If the images are clean and nothing is there, the orbit is wrong.
- With the orbit known, the only time between 2008 and 2032 with V < 23 and more than 45 deg from the Sun is 10 February to 3 September 2019 (`unk_neoeph.py`). No isolated tracklet of the MPC lies on the path.

### 2026-12-23 14:55 ZTF: nothing at the predicted place; the reason is being looked for
- Seven difference images searched with a trail filter (`unk_neoztf2.py`, `unk_neoztf3.py`: one orbit for all images, up to 18 sigma along and 8 across): expected S/N 17 to 45 in each image, nothing seen. Control through the same code: 2008 HS3 on two May 2019 images, trail 4.8 and 4.6 px, S/N 379 and 340, offset 0,0 px. So the ZTF code and the places are right; the orbit extrapolated to 1 to 5 May (through the closest approach) or the object is wrong.
- TESS measurement improved: the template is now drawn along the motion (up to 7 px in 30 minutes). Clean fit of 17 windows from day -2.9 to 12.1 (`unk_tess6.py`, best7.json, step 0.5 d; best8.json, step 0.4 d): chi2 39/74 and 40/80. The TESS path ends on day 12.1; sector 11 never sees the body (earlier note was wrong).
- Blind nulls (`unk_tessnull.py A`, blind_A.json): true family 9.5; 24 moved families and 6 shifts by hours: maximum 5.37, second 5.03.
- Time of the TESS frames checked: TSTART is barycentric, BARYCORR (5.6 minutes) must be subtracted: agrees with the UTC time in the file name.
- Planet table, propagation (0.000 arcsec for 2008 HS3 through 33 days), TESS and Gaia positions agree with JPL.

### 2026-12-23 14:58 The TESS body is certain: it keeps the time table of the orbit
- `unk_tesslag.py` (best7.json): S/N at the predicted place in five separate periods (days -3.2 to -0.2, -0.2 to 1.8, 3.8 to 5.2, 8.8 to 10.4, 10.4 to 12.3): 8.2, 9.3, 7.9, 9.2, 14.6; together 20.1. The same path run too early or too late by 2 to 24 hours: between -3.5 and 1.2. Stacks show a point, and later a trail of the predicted length (tesslag.png). T minus predicted V is constant (about -0.75) while the body brightens by 1.8 mag.
- Control 2008 HS3 (same camera, `unk_hsctl.py`, `unk_hsfit.py`): TESS places right to 0.1 pixel; orbit from three Gaia-like transits plus TESS predicts May 2019 within the stated error (1.0 sigma, and 0.5 sigma with places worsened three times).
- ZTF search by injection: finds a trail of the expected light, but the score demanded the expected magnitude within 25%: a body 1 mag fainter was not accepted. Search is repeated with a free common magnitude.

### 2026-12-23 15:02 ZTF still empty: down to about 1.5 to 2 mag below the predicted light
- Joint search with free common magnitude and masks: injected trail 1.5 mag fainter than predicted is found (score 24), real images best 16.2, null median 16.1, maximum 18.9. Integration checked with small steps (1e-6 arcsec), Moon not near, prediction moves by less than 250 arcsec for any subset of the TESS days, for a common shift of 2 arcsec, for 300 times weaker Gaia weights.
- So either the body is much fainter after the flyby, or a force acts that is not gravity. Next: fit A1, A2, A3 (`unk_neong2.py`), wider ZTF search along the direction of such a force.

### 2026-12-23 15:09 The ZTF absence is real; code checked against JPL
- Straightened strips along the error ellipse (`fig_neoztf.py`, ztfstrips.png): an added copy of the expected trail is obvious in all seven images, the real images hold only star residuals.
- `unk_neoztf.place` after flybys at 0.010 to 0.019 au (2019 FN2, JD6, HN3, JU1; state 23 days before): within 0.04 arcsec of JPL. TESS light curve: 440 frames, S/N 22.9, T - V = -0.56, no period, amplitude below about 0.3: no sign of strong brightness changes (`unk_neolc.py`).
- Extra force: gravity alone fits; A1 = (0.7 +- 0.9)e-7 au/d2; ZTF is empty also along that direction up to 4e-7.
- No DECam, VIRCAM, OMEGACAM image contains the body (68,112 + 79,600 exposures checked). Gaia itself crossed it again only on day 15.6 and 15.8 (0.2 arcsec per second, too fast for its windows). SkyMapper DR4 list is running (`unk_neoarch.py sm`).

### 2026-12-23 15:12 SkyMapper prediction, written BEFORE any image was opened
- SkyMapper DR4 has eight 100 s images on 2019-04-08 (day 5.4, u v v g r u v i) that contain the predicted place (best7.json, error 1.3 arcsec, V 19.48). Mid-exposure places: g 20190408132133-26 at RA 171.4897 Dec -51.5523; r 20190408132333-26 at 171.4909 -51.5528; i 20190408132934-26 at 171.4946 -51.5543 (list: arch/sm_hits.csv). TESS alone (no Gaia) and Gaia alone could not give this. If the body is real, g, r, i must show a source of about 19 to 20 mag within 4 arcsec, moving by 4 to 5 arcsec from image to image, and nothing there in images of other nights.

### 2026-12-23 15:13 FOUND in SkyMapper: third instrument, prediction made before
- In g, r and i (2019-04-08 13:21 to 13:31 UT, 100 s each) a source stands 1.5 to 2.2 arcsec from the predicted places (error 1.3 arcsec), S/N 20, 27, 8, and moves with the prediction while the stars stay (sm.png). About g 20, r 19.4. Next: exact places against Gaia stars, new orbit, new ZTF place.

### 2026-12-23 15:18 Orbit with SkyMapper (best9.json) and a faint trail in ZTF
- Exact SkyMapper places against 33 Gaia stars: 0.9, 0.7, 1.7 arcsec W and 1.5, 1.1, 1.0 arcsec S of the prediction (`unk_neosm.py`; i image disagrees by 1 arcsec, probably a blend, to be checked). Joint orbit Gaia + TESS + SkyMapper (`unk_neojoint.py`): a 1.4713, e 0.3159, i 11.425; ZTF place moves by 66 arcsec only.
- Deep stack of the seven ZTF images with 8,000 to 25,000 Gaia stars masked per image (`unk_neoztf4.py best9 4`): best orbit 0.6 sigma from the centre, S/N 9.7, positive in all six usable images (7.4, 4.2, 1.2, 6.0, 2.0, 2.5), 2.6 mag fainter than predicted. Null (100 sets of moved maps, single bright outliers included): median 5.2, 99% 9.5, maximum 10.0. So not yet certain; a statistic that no single image can fake is next.

### 2026-12-23 15:20 ZTF: the body is there, 2.0 to 3 mag fainter than the H, G law says
- `unk_neoztf5.py best9 4`: statistic = S/N of the stack after leaving out its best image. Real: 7.1 (all images 9.6), 0.6 sigma from the centre of the orbit error. 1000 nulls (whole search each): median 3.1, 99% 4.65, maximum 5.85, none as good. Trail visible by eye in the r images of 2 and 4 May (ztffaint.png). Light over prediction 0.134, 0.086, 0.029, 0.158, 0.100, 0.061 (errors 0.02 to 0.045): r 20.7, 21.5, 21.1, 22.4.
- Meaning: phase angle 81 to 87 deg in May against 44 to 45 deg in the Gaia, TESS and SkyMapper data. The body fades by about 2.5 mag more than H, G (G = 0.15). A dark surface explains at most 0.8 mag; the rest must be shape or aspect. This also explains why the northern surveys did not find it after the flyby. My first search failed because it asked for the predicted brightness.
- Left for the node: week-before null (blind_B), blind control with 2008 HS3, clones to 2126, identity, ADES table, figures, verify.py.

### 2026-12-23 15:27 Orbit of four instruments and the future
- best10.json (Gaia, 17 TESS windows, 3 SkyMapper, 3 ZTF places of 2, 3 and 4 May; 34 days): chi2 54/86; a 1.47135, e 0.31589, i 11.4261, node 216.6747, w 19.7921; the three ZTF places agree with one orbit within 0.4 arcsec although only one direction was free.
- 40 clones (`unk_neofuture.py`): approaches under 0.1 au 1950 to 2126: 1953-05-07 (0.049 to 0.056), 1994-05-09 (0.063 to 0.067), 2019-04-26 (0.0238), 2035-05-01 (0.0190 to 0.0215), 2101-04-30 (0.0148 to 0.0170 au). None closer than 0.0148 au (5.8 lunar distances). Distance of the orbits 0.0123 to 0.0157 au. No danger.
- Best chance to see it again: April 2035.

### 2026-12-23 15:36 Next chances to see the near-Earth body (best10.json, `unk_neoeph.py best10 25.5`)
- 300 clones: 2035-05-01 0.0186 to 0.0221 au, 2101-04-30 0.0145 to 0.0173 au. Faint returns: 2028-09-30 V 23.7 at RA 3.1 Dec +16.4, error 0.03 deg (large telescope); spring 2035: V < 23 from 8 February, V 20.6 on 30 March (RA 149.2 Dec -38.6, error 0.33 deg), V 18.8 on 19 April (150.9 -28.5, 0.7 deg), V 16.6 on 1 May. Only one time between 2008 and 2034 brighter than V 23: February to September 2019.
- Closest orbits in MPCORB: 2026 HT3, 2018 GS11, 2020 HL7 (D 0.066, 0.076, 0.086); integration of all q < 1.4 objects back to 2019 runs (id.log). Jobs: blind_B (week before), blind_C (control 2008 HS3), track.log (known asteroids).

### 2026-12-23 15:38 Why the surveys missed the near-Earth body (`unk_neowhy.py`)
- South of Dec -40 from 5 March to 24 April 2019; reached Dec -30 on 26 April, the day of the closest approach, moving 1,000 to 1,740 arcsec per hour. With the measured fading: nights inside the limits of ATLAS 8 (22 to 29 April), Catalina G96 7 (26 April to 2 May), ZTF 5 (26 to 30 April), all within 10 deg of the Galactic plane. Pan-STARRS 16 dark nights in March at V 21.8 to 21.0 but at Dec -42 to -46, its southern edge.
- blind_B (images a week before) is useless: stray light at the start of the sector (scatter 2.4 to 7.8 instead of 0.8). Replaced by images 3.4 days earlier (blind_B2). blind_C (control) was killed by memory in the shared slice and must run again after blind_B2.

### 2026-12-23 15:45 CORRECTION: the SkyMapper source is partly made of faint stars
- Two Gaia stars (G 20.24, 20.56) stand 2 arcsec to both sides of the r place and one 1.1 arcsec from the g place. With all Gaia stars fitted at their fixed places (`unk_neosm2.py`), the body keeps S/N 3.6 (g), 5.7 (r), 2.7 (i) at the place of best7.json; other i nights at the same place: 0.0 to 0.1. So the places in arch/sm_pos.csv, best9.json and best10.json are biased by stars and must not be used. Next: common offset of the body in the three images with stars fitted, then ZTF again starting from Gaia plus TESS only.
- First draft of verify.py reproduces TESS (S/N 15.5, four periods 7.2, 6.5, 7.5, 12.8; lag test below 1) and ZTF (S/N 10.1 at the places of best10, 0 of 400 nulls) with separate code.

### 2026-12-23 15:49 SkyMapper confirmed with the stars fitted, chain repeated, same result
- `unk_neosm2.py best7`: body fitted together with all Gaia stars at their fixed places: g S/N 12.4, r 19.5, i 10.7, all at one offset of 1.2 arcsec W and 1.2 arcsec S of the prediction (its error is 1.3 arcsec), together S/N 24.8, G 19.30 as predicted from the Gaia brightness. Same place on five other i nights: at most 3.7 within 6 arcsec. New places in arch/sm_pos.csv (error 0.35 arcsec). (The entry of 15:55 had fitted the body only at the exact predicted place.)
- best9 (Gaia, TESS, SkyMapper) chi2 46/80. ZTF search from there (`unk_neoztf5.py best9 4`): the same trail, 0.8 sigma from the centre, S/N 9.7, 7.0 without its best image; 1000 nulls: maximum 5.31. best10 (all four): chi2 48/86, a 1.47137, e 0.31589, i 11.4263.
- Time null (images 3.4 days earlier, 7 families, blind_B2): maximum 5.05. All nulls of the blind search: 37 searches, maximum 5.37, true 9.52.
- Identity (`unk_neoid.py`, 47,060 objects with q < 1.4 integrated to April and May 2019): nearest on both dates 34 deg away (2022 GS3); on 3 April nearest 1.6 deg (2011 FK1) with other motion. JPL knows no asteroid of V < 20 within 0.25 deg of the track at 14 moments.

### 2026-12-23 15:56 Clones with the corrected orbit, radiation pressure
- 300 clones of best10: 1953-05-07 (0.049 to 0.062 au), 1994-05-09 (0.059 to 0.068), 2019-04-26 (0.0238), 2035-05-01 (0.0189 to 0.0236), 2101-04-30 (0.0139 to 0.0170). None closer than 0.0139 au (5.4 lunar distances). Orbit distance 0.0123 to 0.0157 au.
- `unk_neosrp.py`: with all four instruments A1 = 0.00 +- 0.01 e-7 au/d2, area to mass -0.001 +- 0.007 m2/kg.
- verify.py (own code, stars fitted in SkyMapper) passes in the draft. Left: control search 2008 HS3 (blind_C), figures, text, ADES table, cleanverify.

### 2026-12-23 16:00 Node text, figures, tables and verify.py of `unknown-near-earth-asteroid-2019` are written
- Open: number of the 2008 HS3 blind control : found, S/N 36.8 at 0.120 au, true 0.1192 au (blind_C.log); done, then `bin/cleanverify unknown-near-earth-asteroid-2019`, report, delete the TESS frames in data/solarsystem/unk/neo/tess (22 GB, not needed any more).
- Without ZTF (best9, 60 clones): 2035-05-01 at 0.0132 to 0.0300 au, later approaches uncertain, none closer than 0.0132 au.

### 2026-12-23 16:03 Node `unknown-near-earth-asteroid-2019` DONE, cleanverify exit 0
- Clean copy: data/cleanverify/unknown-near-earth-asteroid-2019-1223-155654. All claims reproduced. The 1,344 TESS frames (22 GB) were deleted afterwards; a new blind search needs `unk_tess_get.py` again (sector 10, days 86 to 106, CCD 1 to 3).
- NEXT: node C, the census of unidentified sources as headline (orders in the entries above): rates against distance from the Magellanic Clouds and the Galactic plane, population or limit per class, seven linked objects as proof (graded), verdict table, ADES style table, verify.py. The near-Earth asteroid is now one confirmed object of the census. 2018 VX3 accounts for two of the 58 unmatched tracks; the wide joint fit of one-opposition orbits (`unk_lost.py`, 893 true and 1,771 control pairs) found no other.

### 2026-12-23 16:15 Node C started: rate against the Clouds and the Galactic plane, population plan
- `unk_clouds.py`: no unmatched mover within 20 deg of a Magellanic Cloud (627 transits of known asteroids there, 6 sources later identified). Dec below -30: 5 sources at 20 to 30 deg (125 per 1e5 known transits), 9 at 30 to 45 (45), 13 beyond 45 (13.5). The excess is therefore not made by the Clouds.
  Galactic latitude, dec below -30, sources per 1e5: 13, 40, 16, 8, 10, 31 for |b| 0 to 10, 10 to 20, 20 to 30, 30 to 40, 40 to 60, above 60; no unmatched source at |b| below 5. With the Clouds (12 deg) and |b| below 15 removed the rate still falls from 338 (dec below -60) to 44, 9.9, 1.1, 0.2, 0.3 and 4.0 (above +30).
- PLAN population: (a) class and H of every track by ranging weighted with the catalogue (`unk_class.py`, checked on the 113 known tracks); (b) two lists: objects designated since January 2025 (ground) against type 5 tracks (Gaia), common objects 8; number missing = unmatched objects / efficiency, per class and H; limits where nothing is found.
- 16:25 Jobs: `unk_class.py .4 0|1` (resumable, one parquet per track in data/solarsystem/unk/class/), `neolim.sh` (`unk_neolim.py neo 6`, then `mc 5`), read with `unk_neolim2.py neo|mc`.
  Efficiency per group of transits (`unk_epsfit.py`, objects designated after January 2025): expected 19.3 groups with 2 and 12.9 with 3 or more detected transits, found 7: e2 0.07 (0.02 to 0.17), e3 0.50 (0.34 to 0.67, 68%). No real mover of the search is faster than 82 arcsec/h; 2026 CO4 (near-Earth, 10 transits expected) was not found.
  IDEA: Gaia lists no unidentified near-Earth object with H < 17.75. NEOMOD2 (2312.09406) says 44 to 123 of them are still unknown, Harris and Chodas (2023) about 4%. The null of DR4 can decide this if the search efficiency holds: 95% limit from `unk_neolim2.py`.
- 16:32 Near-Earth test: simulation checked on the 866 known objects with H < 17.75 (group of 2 or more slow transits: 52% in DR4, 47% simulated; 3 or more: 23% and 18%). Chance that the DR4 search lists such an object 0.16 (0.10 to 0.25); for H 17 to 17.75: 0.09; for those the ground had no good chance to see: 0.05.
  None found: 95% limit 23 (if they are like the known ones), 45 (H 17 to 17.75), 83 (never V < 19.5 in the reach of northern surveys). This does NOT decide between NEOMOD2 (44 to 123 unknown) and Harris and Chodas (about 4%): only a limit, to be stated as such.
- Next: `belt.sh` (`unk_neolim.py belt 1`: chance of listing for main belt orbits), then `unk_pop.py`: number missing = sum over unmatched tracks of 1 / (expected number of listed groups).
- 16:45 `unk_class.py` gives two more unmatched pairs of transits with a near-Earth orbit in 100% of the draws: -4171594788 (2019-09-12, G 19.7, ra 196.1 dec +43.8, 46 deg from the Sun, ecliptic latitude +46, 16 arcsec/h; no main belt orbit with q > 1.3 fits at any distance; H about 17.9) and
  -4168889335 (2017-04-08, G 20.0, ra 128.0 dec -19.3, 113 deg from the Sun, latitude -37, 47 arcsec/h; H 15.4 to 19.6). Motion inside both transits agrees with the motion between them. NOT YET CLAIMS: running `unk_neoid2.py` (all 47,060 objects with q < 1.4 integrated to both dates, neoid2.log); no ITF tracklet near, ZTF has 5 images 5 to 7 d away (depth 19.0 to 19.4).
  If both stay unknown, the count of near-Earth objects with H < 17.75 in the search is 0 to 2, not 0, and the limit above must be redone.
- 16:47 Class code checked on 112 tracks of known asteroids: near-Earth 2 true (2026 LO4 with a 0.72 au, 2018 SM1), both with probability 1.0; Mars crossers 15 true, 18.9 expected; H true minus median +0.15 (16 to 84%: -0.21 to 0.53). Unmatched: 3.2 near-Earth, 16.4 Mars crossers, 38 main belt; H < 17: 7, H < 18: 33 (tracks, not objects).
  Archives: CATCH (catch-api.astro.umd.edu/fixed, ATLAS since 2015, Catalina images since 2019-11: also useful for the objects A to G), NOIRLab, CADC. Track -4171594788 lies in TESS sectors 15/16 (days before and after 2019-09-12): test it there with the TESS code of the near-Earth node. Track -4168889335: nothing deep.
- 16:50 New idea: public DECam images (NOIRLab archive) reach G 23, so every unmatched track in the south can be looked up in the days around its Gaia date. `unk_declist.py` downloads the image list (decam/list.parquet), `unk_dechit.py` finds images that contain the allowed orbits of each track (and of objects A to G). -4171594788 is just outside TESS sectors 15 and 16 (edge at dec 44.3 and 45): no test there.

### 2026-12-23 19:52 Resumed (limit over). DECam list ready, two more unknown near-Earth objects
- `unk_neoid2.py` done: neither -4171594788 nor -4168889335 is one of the 47,059 designated objects with q < 1.4 au (nearest with similar brightness 5 deg away with 85 arcsec/h different motion; 1.9 deg away but 2 mag fainter). Control in the same run: the track of 2026 LO4 is found at 0.03 deg. Both are unknown near-Earth objects seen in one pair of transits only (ranging; no second detection yet).
- decam/list.parquet: 1,401,076 calibrated images. Within 6 d of a Gaia track: 12 tracks have images (hits_tracks.csv), -4160833562 and -4158277800 (object G), -4158942881 (A) among them. Over all years: A 25, B 95, C 11, E 22, F 23, G 19 images (hits_objects.csv). Plan: cutouts of the right CCD, prediction first (`decam/pred_*.csv`), stars from Gaia fitted, null at shifted places.
- 20:08 DECam CCDs can be fetched one by one: astroarchive.noirlab.edu/api/retrieve/MD5/?hdus=0,N (5 MB, 90 s each; extension N = CCD N in recent files; layout in decam/layout.csv for CCD 1 to 37, the rest by symmetry 63-k at (-x,-y)). Better first step: the NOIRLab Source Catalog DR2 (table nsc_dr2.meas, all single measurements of DECam to end of 2019, public TAP of the Astro Data Lab): search it at the predicted places before images are fetched.
- 20:32 FIRST INDEPENDENT DECam DETECTIONS (places written before in decam/pred_nsc.csv, log nsc.log; NSC DR2 measurements): object G 2019-08-08, i 20.90 at 0.33 arcsec from the prediction (error 0.35, expected G 20.84): G is no longer only probable. F 2018-05-18, two images, 0.17 and 0.15 arcsec (g 21.02, r 20.72, expected 20.57). A: 0.04, 0.10 arcsec (2017-03-18, 2017-02-14). Chance for a measurement within 0.5 arcsec about 0.002 to 0.01 per image.
  Not seen: A on 2017-01-31 (4 images, no measurement in 34 arcsec: hole in the catalogue there, to be checked in the image), G in September 2015 (VR 21.5, crowded, nearest 7 and 10 arcsec, error 1.3), B, E too faint or between chips. NEXT: images of these cases; then `unk_nsctrk.py`: single measurements along the allowed curve of every unmatched track.
- 20:49 `unk_decimg.py` (one CCD, body and Gaia stars fitted together, place written first in decam/pred_img.csv): object G on 2019-06-23 z band S/N 50, 0.07 arcsec from the prediction (error 0.10), G* 20.51 against 20.18 predicted. G is CONFIRMED by two DECam nights. `unk_nsctrk.py 8 0` running (nsctrk_0.log): blind search of all unmatched tracks in NSC DR2.
- 20:57 TESS WORKS for faint main belt type tracks (`unk_tesstrk.py ID SECTOR 1`, TESScut cubes in data/solarsystem/unk/tesstrk, distance follows from the parallax between TESS and Gaia, 0.01 au). Blind, all orbits allowed by Gaia, +-1 d:
  -4160180129 sector 3: S/N 18.9 (50 null paths across the family: max 3.7), T 19.4, a 2.64, e 0.36, i 29, q 1.70. -4161390590 sector 13: S/N 10.7 (null max 4.7), T 19.2, a 2.62, e 0.39, i 28.6, q 1.59. Two more unmatched tracks are real bodies with a distance. NEXT: -4157492022 and -4164870404 (sector 10), D in 17 as control, then `unk_tessgrow.py` (whole sector, joint orbit with Gaia), then links in ITF and DECam.
- 21:12 Paused for a cross-audit of six cluster nodes (audit.md). Running detached: tesstrk/run1.sh, grow_4160180129, unk_nsctrk.py 8 0, unk_catch.py 5.

**21:55 audit done.** `audit.md`: PASS alignment and open cluster pairs; HOLD until reworded globular cluster pairs; FIX black hole limit (4 not 2 percent), runaway stars, NGC 3201 (Wan et al. 2021 missing). Back to TESS, NSC and image searches.

### 2026-12-24 01:05 Comet node: the five excluded asteroids tested, none real (`reply.md`)
- `comet_five.py`, `comet_five_raw.py`: 143473, 345022, 405493 are one false transit each; 48718 (Juno at 0.0006 au, January 2018) and 1764 (Edna, October 2014) come from the linear treatment of encounters: full integration gives A2 1.46 +- 0.75 and 0.66 +- 0.65. Limits unchanged.
- By-product: 48718 weighs Juno: with A2 = 0 the raw fit wants GM 0.976 +- 0.012 (formal) times 1.815 km3/s2. Not followed up.
- Usage limit in between killed all detached jobs of the evening. Back to the unknown bodies: restart `tesstrk/run1.sh`, `unk_tessgrow.py -4160180129 3`, `unk_nsctrk.py 8 0`.

### 2026-12-24 02:25 Three new ways to find the unmatched bodies again all work
- TESS plus DECam: -4161390590 followed through all of TESS sector 13 (47 pieces, rms 0.99 errors, 27 d), then FIVE DECam nights (`unk_imggrow.py`: 2019-05-17, 06-23, 07-29, 07-30, 07-31; offsets 0.03 to 0.8 arcsec at errors of 0.13 to 2.6): 75 d arc, a 2.6343+-0.0001, e 0.4012, i 27.615, q 1.577, H 17.9 (Mars crosser). No MPC tracklet, not in MPCORB. grow3_4161390590.json.
- NSC (`unk_nsctrk.py`): -4163972963 has two DECam sources 9 min apart, 5.7 d after Gaia, S/N 118 and 131, each place empty in the other image, magnitude as predicted: a 3.13+-0.16, e 0.39, i 24.1, chi2 +0.9. Null: 8 shifts, 47 pairs, one fit with chi2 below 5, at another motion and magnitude check needed.
- ZTF (`unk_ztftrk.py ID W`, difference images, all allowed orbits, null with every image shifted on its own): -4158592381 found at 13.1 without its best image (null max 6.3), in all 7 images (4.2 to 9.2 each): a 2.97, e 0.26, i 15.2. Queue `ztfq.sh` for the other northern tracks and for the controls D (-4159179792) and E (-4164401278).
- SkyMapper object table (`unk_smtrk.py 8 0`): nothing. Tools: `unk_grow2.py` (MPC, NSC), `unk_oimg.py` (images of an orbit), `unk_imggrow.py` (DECam growth), queue `tesstrk/run2.sh`.

### 2026-12-24 Unknown bodies: state after TESS, ZTF, DECam and the wide net; GD-1 audit
- -4161390590 is the LOST asteroid 2002 PB161 (19 d arc of 2002): element distance 0.0002, joint fit chi2 +5.9 for 24 numbers, 2002 residuals 0.28 arcsec, arc 6,201 d (`unk_pb161.py`). A recovery, not a new body. `unk_lost.py` had missed it (3 starts only), so `unk_lost2.py` with more starts; control 35 of 38 found.
- -4158592381 NEW: 52 ZTF images, 12 isolated tracklets (F51, F52, G96), a 2.9744, e 0.2625, i 15.221, H 17.20, arc 5,878 d, chi2 184/278; nearest MPC orbit D 0.037 (random level 0.026).
- -4160180129 NEW: TESS sector 3, tracklets ZWBDAFD, P10KLka, P107arP, NSC 2013-04-21; a 2.6451, e 0.3647, i 28.943, q 1.68, H about 17.8, arc 2,081 d, chi2 57/108; nearest D 0.030.
- -4163972963 probable (two DECam sources 9 min apart); -4164870404 promising (TESS sector 10, 6.2 against null 3.1), growth not successful yet; -4157492022 not significant.
- A to G: none in MPCORB by elements (`unk_elemchk.py`). E against 2010 TA233 (D 0.0146) still to be checked directly.
- WIDE NET (`unk_wide.py 120 SHIFT all 0 1`, queue `wide.sh`, nulls 9, -13, 23, -31, logs wide_all_SHIFT.log, end marker wide.done): all isolated tracklets within 120 d whose place and motion fit the Gaia orbit family. Controls recovered from Gaia plus tracklets alone: A (from each of its two tracks), C, E, -4158592381, -4160180129.
- Mistake: object A (-4160252528 + -4158942881) was first reported to the coordinator as a new find of today; corrected at once. Rule: compare every hit with the A to G list before reporting.
- ZTF queue `ztfq.sh` ended early without its marker: still to run -4159179792, -4159400358, -4171594788, -4164401278 (one at a time, only when a process slot is free).
- Audit of node star-stream-gd1-calm-sideways: FIX (audit.md, last section).

### 2026-12-24 Wide net, second version (`unk_wide2.py`, 30 times faster); rule frozen BEFORE the null runs were read
- Coordinator's points: positions (not only elements) against the whole MPC file at three dates; rule from the nulls first; name the surveys; census by magnitude; 2027 ephemeris; tracks no main belt body can have first (three: -4171594788, -4168889335, -4157684062, nothing found for them in W 120).
- Rule R1 (frozen now): a link counts if the orbit started from Gaia plus one tracklet (place and motion both fit) then accepts at least TWO more tracklets, each at chi2 below 20 in place and in motion, joint chi2 per number below 1.5. One further tracklet only = candidate, not counted. Magnitudes are compared afterwards (all within 1.5 mag of one H), not used in the search.
- Shift 0 with the first version gave four new hits: -4167170554 (a 1.90, i 21.9, Hungaria region), -4161537028 (6 tracklets, 12 yr), -4160841798 (5), -4158895344 (4). They are not claims until the eight null runs (9, -13, 23, -31, 37, -43, 51, -59 d) are read.
- Fault of the first version: narrow orbit families (A, E, F) were lost by the prefilter; repaired and tested on A, B, E, F.

### 2026-12-24 07:20 First null of the wide net is empty, six new links, one more TESS body
- Shift 0 (56 tracks): rule R1 passed by A (two tracks), B (two), C, -4158592381, -4160180129 and SIX new ones: P10PLJ8 (-4167170554, a 1.901), ZTB5F46 (a 2.699, 6 tracklets, 14 yr), P10zZER (-4161537028, a 3.264, 6), P10EhUc (-4160841798, a 2.360, 5), P10KLZX (-4158895344, a 2.761, 4), P10IRGo (a 2.741, 4). Null +9 d: no link with even ONE further tracklet, only 2 joint orbits with none.
- One further tracklet only: D (two tracks), E (known), -4163298756 (P10DzLB) and -4158698205 (P10HSyo): candidates for growth.
- -4164870404: TESS +-6 d gives S/N 9.71 (null of 50: max 3.58; +-3 d gave 6.16), same orbit: a 2.640, e 0.446, i 25.3, q 1.46: a real body.
- Identification: `unk_known.py` (places of all 1,603,515 orbits of the MPC file of 23 December 12:41 UT at three dates near its epoch, one-opposition orbits included) and `unk_desig.py` (direct test of the nearest names): none of A to G, -4158592381, -4160180129 and the first four new links is known; all their tracklets are still isolated in the file of 24 December.
- `unk_pop.py` ran, but its control (class B) is not the right group: to be replaced by tracks of objects with designations after the DPAC list.
- 07:30 `unk_deep.py` (now starts from the orbit of the wide net) grows six of the ten links with one or two tracklets to arcs of 4 to 15 years: P (P10U7OI), Q (P10BA4m), R (P10HVTu, 10 tracklets or more), S (P10GfpW), T (P10A0v4), U (P10DzLB). Not grown: YCA959A (-4171525623, a 2.797, e 0.636, q 1.017, i 6.6: near-Earth if real), P10EHeM, P10CAvZ, P10HSyo. Nulls 9, -13, 23, -31 d running (deepq.sh, deepn_SHIFT.log).
- Names now in objects.txt: A to G as before, H = -4158592381, I = -4160180129, J to O = six links of the wide net, P to U = six of the deep growth. 21 bodies, 24 of the 56 tracks. Next: nulls, final joint orbits (`unk_deep.py final`), leave-one-out, `unk_known.py`, then the wide net with W 400 for the rest.
- 07:35 Deep growth nulls (9, -13, 23, -31 d): 32 tracklets tried, 8 joint fits, NONE with a further tracklet (real: six of ten). Wide net nulls 9 d (56 tracks) and -13 d (32 so far): no link with even one further tracklet (real: 18 of 56 tracks).

### 2026-12-24 11:00 After the usage limit
- Nulls: wide net 9, -13, 23 d complete (3 x 56 tracks): no link with even one further tracklet. Queue far.sh: wide net W 450 for the 32 tracks without a link (far_all_SHIFT.log, nulls 9, -13), then more nulls of W 120.
- Leave-one-out over all 21 bodies: 108 tracklets, each predicted without itself, none beyond the 1 percent level of the error ellipse, 106 ellipses smaller than 60 x 3 arcsec.
- **Q IS KNOWN: 2026 RW35** (one opposition, 58 d arc in 2026) at 0.006 deg on three dates. 20 bodies remain. The others: nearest name 0.64 to 2.6 deg away.
- -4164870404: TESS +-11 d S/N 14.7 (null max 5.7), a 2.617, e 0.442, i 25.13, q 1.46.
- **YCA959A is a chance match, no near-Earth object.** The joint orbit puts the body at 0.42 au on 2017-01-31 where it should have G 23.5 (H 23.8 from the Gaia magnitude); the tracklet has V 21.4. The nulls give 9 such single links in 168 searches, four of them with q below 1.25 au. So a link to ONE tracklet means nothing (3 found, 3 expected): P10EHeM and P10CAvZ stay unproven too. With one more tracklet the nulls give 0 in 168.
- 11:10 `unk_oneopp.py`: all 216,414 one-opposition orbits integrated to the date of their last observation (cache oneopp_places.parquet) and compared with each body there. Control: 2002 PB161 found at 0.004 deg. **B = 2010 MQ75** (WISE, 2 days in June 2010; all 17 WISE positions within 3 arcsec of the orbit of B): known but lost. Q = 2026 RW35. All others: nearest object 0.17 to 1.1 deg with another distance (P against 2024 KZ5 at 0.010 deg is chance: 5 deg off a month earlier). **19 bodies without any name**, 2 recovered lost ones (2002 PB161, 2010 MQ75), 1 found by others in 2026.
- -4164870404: no isolated tracklet (`unk_tesspt.py itf 0`), DECam within 6 d after Gaia: two images next to a g 16 star, one night between chips.
- 11:20 `unk_H.py` (magnitudes were never used in the linking): H from Gaia and from the ground agree for all bodies (scatter 0.1 to 0.4 mag; only G has two bright N94 values). `unk_table.py`: node_orbits.csv, node_ephemeris_2027.csv: errors in 2027 0.2 to 18 arcsec, all findable; brightest V 19.8 (G, May), 20.1 (O, August), 20.3 (A, December), 20.6 (F, April).
- `unk_pop.py`: tracks of PB161, B and Q taken out of the unmatched set.

### 2026-12-24 12:00 Audit of C-19 (FIX), node on the unknown bodies written
- Audit `star-stream-c19-warm-only-in-orbit-plane`: FIX, `audit.md`, code `data/solarsystem/c19aud*.py`. New: slope of the speeds across the width; spread along the normal of the orbital plane 3.3 km/s, not 1.6.
- **CORRECTED: "main belt 99.95 percent complete at H < 18" was wrong.** The 430,478 known objects of `unk_pop.py` are only those within reach of Gaia (mean number of runs above 0.05). The whole belt has 895,141 known objects with H < 18, of which 12,215 were named in 2025 and 2026. The statement now goes by brightness (`unk_popx.py`, census.csv): magnitude at quadrature at perihelion below 20.25: 375,319 known, 204 (107 to 399) missing; control 105 (45 to 221) against 99 true. Inner belt H < 17: 76,246 known, none seen, below 7.
- `unk_alerts.py`: table gaiadr4.sso_alerts by transit_id: 22 of the 170 moving runs were alerts, 7 of the 52 unknown ones (L, G, U, -4163860993, -4163321255, -4162346969, -4156683932).
- The DPAC list of names is Astorb of 15 January 2025 (2612.06191), as inferred before from the names.
- First run of `verify.py`: 4 claims failed, one cause: planet table began at day -300 (March 2009), body H has a series of October 2008 (8U88AA2, G96), so the planets were extrapolated. Table now from day -1500, outside not a number. Memory of the ITF reader lowered (was above 6 GB).
- Order to rebuild the node data: `unk_nodedata.py`, `unk_popx.py`, `unk_ephem.py`, `unk_ades.py` (the first overwrites tracks.csv and ephemeris_2027.csv).
- Wide net W 450 for the runs without a link still running (`far.sh`): so far only single chance links.
- Coordinator wants after SLUG READY: three proposals for the next goal with power forecasts (encounter masses, binaries by wobble, Yarkovsky drift of families, hyperbolic visitors among unlinked series).

### 2026-12-24 12:20 Forecasts for the next goal (no result opened beyond the counts given here)
- **Fast movers in the isolated file** (`data/solarsystem/fcfast.py`, fastpairs.csv): 16,850 tracklets move at 0.6 to 8 deg per day with a good rate. Pairs on nights 1 to 3 apart that extrapolate onto each other (12 percent in place and motion, both ways): 239 pairs in 148 groups, 30 groups with three or more tracklets. File shifted by 9, -13, 23, 40 days: 0 pairs in each. Half of the pairs are of 2025, mostly from Rubin (X05). Not checked yet: names in today's MPC file, artificial satellites, same submission.
- **Densities by size** (`fcdens.py`): median mass error of the 74 bodies measured for the ultradense node 0.25e18 kg. All belt bodies with that error: 45 to 60 km 268 bodies, mean density to 0.15 g/cm3; 60 to 80 km 0.11; 80 to 100 km 0.11; 100 to 150 km 109 of 126 bodies above 5 sigma. (Sizes from H with assumed albedos, 20 percent error of size cubed, 0.6 g/cm3 true scatter.)
- **DPAC's 718 asteroid moon candidates** (2612.04628): null with whole visits flipped is not in their paper as far as I read; not forecast in numbers.
- W 450 net: 16 of 29 runs done at shift 0, no link by rule R1.
- `verify.py`: join of sso_alerts in the archive times out; replaced by two simple queries.
- TESS sector files (22 GB) deleted one by one; data/solarsystem is 52 GB.

### 2026-12-24 12:21 SLUG READY unknown-asteroids-seen-by-gaia
- `bin/cleanverify` exit 0 (data/cleanverify/unknown-asteroids-seen-by-gaia-1224-121056), 21 claims. Earlier clean runs failed on (1) the planet table (now from 2001) and (2) the archive join of the alert table (now two queries). No tolerance was changed.
- Waiting for the choice of the coordinator among the three proposals (fast movers in the isolated file; densities by size; DPAC moon candidates). Wide net W 450 continues.

### 2026-12-24 New goals of the coordinator
- **Family drift: CLOSED** (at the realistic drift about 3.5 sigma for the full sample, but background asteroids show the same signal; no decision to expect).
- A. Fast movers in the isolated file, half a day as a life test: names in today's file, artificial satellites and heliocentric spacecraft, double submissions; then orbits, sizes, q, distance to the orbit of the Earth. Go on only if at least about 5 unnamed bodies with q < 1.3 au and usable orbits remain. A body within 0.05 au of the Earth's orbit and larger than about 100 m: tell the coordinator at once, alone, with errors. Nothing to the MPC. Say which ones the discoverers followed up.
- B. Density against size: measured diameters only (real scatter between methods), groups by size and class, injected masses, null with fake perturbers of zero mass, frozen model of the question. Long computing starts now in the background, 3 processes at most in all.

### 2026-12-29 Restart after five lost days (24 to 29 December); credit check of all nodes (order of the coordinator)
- State found: `fast_id.py` (24 Dec) and `fast_fit.py` (26 Dec) had finished; nothing of goal B had been started; no process alive.
- W 450 net (goal before A and B): 29 tracks at shift 0. One link passes the letter of the rule (-4171525623 with W84 N347078, N349927, N349925), but the three series are one half hour of one night and the track had 8,025 joint orbits: counts as one single link, no evidence. I stopped my own far.sh; no shifted runs needed. W 450 CLOSED.
- Today's MPC files: `unk/new29/`. Skydex (4,911 texts) searched for all 25 Gaia numbers and 108 ground series; Zenodo (37 queries, `zen.py`, `zen2.py`), GitHub, web.
- **Skydex gaia-dr4-unmatched-sso-identified (GoodBadBitcoin, 13 Dec, extended 18 Dec 2026) linked six of my 19 first:** D, T, U (13 Dec), A, F, G (18 Dec), and B without knowing that it is 2010 MQ75. Its eighth body (-4160755723, -4157390683 with SQ713F3, P21ZSdM, P222us1) is not in my table (no series within 120 d); repeated here, it holds (`eighth.py`: third series predicted to 0.2 arcsec, chi2 43/170). F was sent to the MPC by them on 19 Dec. 13 of 19 stay new.
- ClaireBookworm sci-publications 0267e540 (3 Dec 2026) first said that most of the 1,957 sources are fixed stars. Flanagan, Zenodo 25143870 (13 Dec): 40 known asteroids. Mathur, Zenodo 25213981 (14 Dec): 28 links in the isolated file, none of my series.
- No earlier work found on: wrong names in DR4, the April 2019 near-Earth asteroid, ATLAS star motions, Polyhymnia masses. Partial: Jordan, Skydex (22 Dec) fitted A1 to A3 for 7,302 orbits with 4,505 main-belt asteroids; its outlier (1104) Syringa has A3 4.8 +/- 1.1 (1e-13) in my census too (4.3 sigma), A2 zero.
- Goal B: nobody found with masses of many bodies or density against size from the epochs; Mathur has Thisbe (13 Dec) and Sylvia (11 Dec). Read before solving: Bayraktar, Zenodo 25572628 (motion and brightness dependent along-scan offset of DR4 asteroid positions).
- Texts changed: content.md of six nodes, node.json of unknown-asteroids-seen-by-gaia, two status fields in its tracks.csv.

### 2026-12-29 Goal B started: encounters
- `dens_enc.py` (running, 2 processes, `data/solarsystem/dens/enc.sh`): 861 belt bodies with D >= 40 km (of 1,121; the other 260 are Trojans, Centaurs and Kuiper belt objects without close passes) and 861 fake twins: the same trajectory 40 days early, number + 10,000,000. Per bin the 60 best targets of each, ranked by a forecast of the information (`infomodel.py`).
- `joint.py`: new optional twins in `force=` (a millionth of the mass, column rescaled); without them nothing changes.

### 2026-12-29 15:55 FROZEN MODEL of goal B (written before any density of the new solution was computed or seen)
**Question.** Does the mean density of main belt asteroids rise with size between 40 and 300 km as closing pores predict, and at which size?
**Sample.** Bodies of the belt (2.0 to 3.75 au), D >= 40 km, with at least one MEASURED diameter (thermal, occultation, adaptive optics, shape model scaled by one of these). Groups: C-like (cplx C, Ch, B), P/D-like (P, D, T, Z), S-like (S, K, L, A, R, V), M/E (M, E, X with albedo above 0.1). X with albedo below 0.1 counts as P. Bodies without class: out. Known binaries keep their system mass and the diameter of the primary (a few percent). Ceres, Vesta and Pallas are left out of the fit (differentiated or dominant), shown only.
**Diameters.** Weighted mean of ln D over independent methods. Each method gets one offset and one scatter, measured from its differences to the others in this very sample, never the catalogue errors. The mass is fitted for the given measured diameter (m = rho(D) pi/6 D^3 times the mean of the volume error), so diameter errors do not tilt the slope.
**Masses.** One linear solution of all masses with full covariance from the general run plus the dens run, targets with an imprecise kick removed (`quadbad`), prior of the 40 km bodies ten times their reference mass (no pull towards it), smaller bodies 0.5 of the reference.
**Model.** ln rho = alpha(group) + beta ln(D/100 km), one beta for all, Gaussian intrinsic scatter s (one). Maximum likelihood with the mass covariance.
**Predictions.** Closing pores: small C-like bodies 1.3 g/cm3 at 50 km, 1.9 at 200 km (grain density 2.2 to 2.9, porosity 45 to 50 falling to 15 to 25 percent), so beta = +0.27; pressure at the centre passes 1 to 5 MPa at D = 110 to 250 km, where the rise should sit. Constant porosity: beta = 0.
**Forecast of the power** (errors per size bin from the general run alone): sigma(beta) = 0.073 for C-like, about 0.06 for all groups; 0.05 if the dens run doubles the information. The prediction would show at 4 to 5 sigma, and beta = 0 would exclude it.
**Decision.** Rise: beta > 0 at 3 sigma. No rise: beta + 1.64 sigma < 0.135. Else undecided. Error of beta: the larger of the formal one and the scatter in the nulls. Then, only if it rises: step model rho_low, rho_high, D_t with width fixed (exponent 4 in D) against the power law, 90 percent range of D_t.
**Nulls and controls, all through the same code.** (1) 861 fake twins with zero mass: their "densities" must be 0 on average in every size bin and class, and their scatter gives the true error. (2) 200 sign flips of whole visits. (3) Injection: every body and every twin gets an extra mass of random size (0 to +1 reference mass) in the raw residuals; recovered fraction by size bin must be 1 within 5 percent, else the masses are corrected and it is said. (4) Bodies with masses from satellites or spacecraft, and Thisbe (Mathur 8.6 +/- 0.3, ours 8.8 +/- 0.1). (5) beta with only the dens run, only targets with ground data before 2010, only Gaia-weighted diameters, thermal only, occultation and AO only.
**What would kill it.** Twins with a nonzero mean; beta that changes by more than 2 sigma between diameter methods; an offset by motion or brightness of the DR4 positions (Zenodo 25572628).

### 2026-12-29 Goal A closed: fast movers of the isolated file
- 148 groups on nights 1 to 3 apart. Groups 1 and 2 (April 2006, bright) are pieces of comet 73P. Named in the file of 24 Dec: 2018 VB7, 2003 QZ30, 2019 YY, 2025 NB, 2025 SU2.
- **Between 24 and 29 December the MPC named 16 more bodies in 18 of my groups** (Rubin series of June and July 2025: 2025 NW671, NC672, NR673, MM445, ND677, NE672, MY451, ON909, OH909, NV672, MA452, NV674, OG909, NA677, OB910, OJ909; group 108 = 118 and 113 = 128 are one body each). My orbits agree: every series lies within 0.002 deg of the named orbit. The method works, but Rubin linked these itself (one name on all nights).
- Still without a name, q < 1.3 au, three or more nights: RL025VR (H 24.2), f74f683 (H 21.9, 110 to 245 m), RL025Z0 (H 23.6), MDQH027 (H 24.6), C1FDRW5 (H 20.6, 200 to 450 m, q 0.906, i 43, June 2026), MT9O701 = MTAQ764 (H 24.9). Five of six were linked by the discoverers under one name. For the first three one more Rubin night was found (6 to 17 days away), also under the same name; shifted files gave none.
- The rest have two nights: orbits too poor for a claim. Distance to the orbit of the Earth: none is both within 0.05 au and clearly above 100 m (C1FDRW5: 0.10 au; the two nearest cases are the known 2003 QZ30 and a Rubin body of 45 to 100 m, now 2025 MM445). Satellites: no group fits an orbit bound to the Earth; spacecraft at L2 were not checked one by one, since the field is closed.
- **Decision: STOP.** Only one of six is a link of mine; the field is worked out by Rubin and the MPC.

### 2026-12-29 16:00 Goal B: runs
- The machine stopped dead at 15:38 (cause unknown); all files of that time checked, one empty file redone.
- `plan.py`: the general run already holds every useful pair of a target and a real body (missing pairs: 1.5 percent of the forecast information of the median body). So no new integrations for real bodies. `dens_run.py gen 0 1` reduces the general files again with 200 flips and a random injection (160 s per bin, `dens/gen.log`); `dens_run.py twin k 2` integrates the 40 best targets of each fake twin (68 percent of the information).
- `dens/chain.sh` (detached): waits for the encounters, then clean check of unknown-asteroids-seen-by-gaia and the twin run side by side. Restart after a crash: `enc.sh`, `dens_run.py gen 0 1`, `chain.sh`; all skip finished bins.
- Diameters (`dens_dget.py`, `dens_diam.py`, SsODNet): five independent experiments. Real scatter 6 to 7 percent for each of IRAS, AKARI, WISE and occultations, 10 percent for resolved shapes; offsets below 1 percent and no change with size (slopes 0.01 to 0.02 +/- 0.02 per e-fold). Median error of the mean diameter 3.3 percent.
- Bayraktar (Zenodo 25572628): along-scan offset of 20 to 53 ms times the motion, growing with faintness. It moves almost no single orbit; for sums over many targets the twins must show it.
- First bin only: injected masses come back at 0.916. To be repeated with all bins (the prior plays a part there). No density looked at.

### 2026-12-29 20:15 Audit of unknown-asteroids-seen-by-gaia worked in; why series were missed
- **Cause:** the last search window reached 2,500 to 2,600 days beyond the dates already used. 5R5C867 (E12, 2005; 2,802 d away), IUe9566 (F52, 2026; 2,670 d) and SN9D479 (G96, 2011; 2,929 d) lay outside it. Place and motion fitted well (chi2 of place 1.0, 0.9, 1.5).
- Added to I and J: chi2 13.6/64 and 14.9/52, arcs 20.6 and 13.0 years, error in 2027 0.6 and 0.8 arcsec (before 18.2 and 12.7). All other bodies unchanged. Leave-one-out: 111 series, all predicted inside 60 x 3 arcsec, worst chi2 8.1 for 2 numbers.
- `data/solarsystem/regrow.py`: whole file 2002 to 2026 again (windows to 9,000 d, ellipses to 3,000 arcsec) for A to U: no other series; file moved by 9 and -13 days: none. `wide9k.py`: the 27 runs without a link with the same wide windows: no new link (-4158698205 keeps one further series only, not counted by rule R1).
- Census unchanged. Control: 57 of 116 of the weight from the six calibration asteroids (Clusters); objects of one season 31 (0 to 66) against 37 true, repeated here with their script. Text says so now.
- Eighth body of the Skydex list repeated at 9 June 2026: a 3.3594, e 0.3745, i 23.670; chi2 43/170. Now in `data/eighth_body.json` and in verify.py. Title: 20 bodies, 19 with places for 2027.
- The control of the wider census itself was not repeated.

### 2026-12-29 20:20 Goal B: why injected masses came back at 0.916, and the frozen correction
- **Not the prior** (expected share with these priors 1.000 for the strong bodies, 0.21 to 0.98 for weak ones; found/expected 0.93) and not the step size (injection is linear in the same mass columns).
- **Cause: the outlier cut and the noise scaling of the first pass.** They see the full mass signal as misfit where the prior holds the mass back, and remove part of it. The loss grows with the strength of the injected signal: 0.997 +- 0.12 (S/N < 1), 0.975 (3 to 10), 0.936 (above 30) without Ceres, Pallas and Vesta (inj1.py); those three alike, 0.92 to 0.94.
- **Correction (frozen before any density):** second pass `dens_run.py gen2`: subtract the masses of the first global solution from the data, choose outliers and noise again, add the masses back in the equations. One bin, same bodies: ratio 0.915 +- 0.003 -> 0.997 +- 0.003 (S/N > 30), 0.965 -> 1.000 (10 to 30), 0.980 -> 0.999 (3 to 10). No factor is applied to any mass.
- Unit slip in `dens_fit.py` found by the size of the forecast errors (volume a factor 1000 off), repaired before use. Reference densities (prior model) have median 2.06.
- Order now: gen (20 bins) -> dens_solve g -> gen2 -> dens_solve h -> twins (start from the h masses) -> dens_solve m -> dens_fit twins, flips, inject -> only then open.
- Prediction and power stay as frozen at 15:55. Twins as test of the motion offset (Zenodo 25572628): condition for opening: weighted mean density of the twins 0 within 2 sigma overall and in every size bin within 3 sigma, and no slope with size (fit of the same slope to the twins). Extra test written now: add the published offset (20 to 53 ms times the motion, growing with faintness) to the Gaia rows of all targets and read by how much masses and slope move; it must stay below 0.3 of the formal error of beta.
- Prior art searched today: Skydex, Zenodo, web. Mathur (Zenodo 25165550, 25104083) has eight masses, Thisbe too high in the DR4 model, Sylvia missing from it. Nobody has density against size from DR4.

### 2026-12-29 20:30 Goal B: the motion offset is in our data and goes into the solution (frozen before any density)
- `dens_run.offset`: k(G) of Bayraktar (Zenodo 25572628, table k_by_magnitude) times the apparent motion along the scan of every transit (two-body velocity of the asteroid minus Gaia). First 1,278 targets of bin 0, masses free: share of the published offset found in our residuals **0.760 +- 0.021** (G < 17: 0.69 +- 0.06, 17 to 18.5: 0.74 +- 0.03, 18.5 to 19.5: 0.82 +- 0.03, fainter 0.66 +- 0.08). Independent confirmation, right sign. The rest may be the constant part, which depends on the place of Gaia along its orbit (his own caveat).
- So it does not cancel by itself. **Frozen treatment:** one free scale of this offset in each of four ranges of brightness (0, 17, 18.5, 19.5, 23), solved together with all masses (`dens_solve.py`). Variant without it (`dens_solve.py h 0`) to show how far masses and slope move. Same for the twins.
- Test of the new code on 400 targets: works, injected masses back at 0.996 +- 0.006 (expected 1.000).
- Chain: `dens/chain.sh` (detached, restartable): gen -> solve g -> gen2 -> solve h -> twins -> solve m; end marker `dens/chain.done`.

### 2026-12-29 21:00 ERROR of method in no-hidden-comets-in-main-belt (question of the coordinator), repaired
- **Where:** `limits.py` line 14, `limits2.py` (`P=norm.cdf(z-ZT)`), node verify.py `table()`: completeness from the error of the QUIET asteroid. The census threshold itself is global (6.5, from pooled flipped data), so a signal does not raise its own null. But the injected fit was never compared with it.
- `census.py` had injections of 3 to 20 sigma through the same fit (error, outliers, noise included; not the quality cuts). They were never read against the limit: found 0.67 at 7 to 8 sigma where 0.83 was assumed, 0.89 at 8 to 10 (0.99), 0.96 at 10 to 13 (1.00). Share of the force median 0.96, error up to 1.5 times larger.
- **Larger:** forces like 238P are 70 sigma in the median. `e2e_force.py` plants them and runs the whole chain (Gaia-only orbit, ground gate, repair loop, robust fit, cuts, threshold). Inside the census only 0.26 of the assumed number is found (238P, whole belt; outer belt 0.85): the cuts throw the asteroid out (nothing left above 80 sigma).
- **Repair:** second stage with the force in the model before outliers are cut (`e2e_force.fitA`). Planted: found/assumed 1.00 (238P) and 0.99 (358P) in the whole belt, 0.90 +- 0.01 and 0.94 +- 0.01 in the outer belt (3,016 objects each), 0.73 for weak gas in the outer belt (83 of 114, all 256 objects tested). All 2,425 planted above 20 sigma found.
- **Real data, second stage (`stage2.py`):** 1,067 belt objects that failed a cut: one passes at 8.7 sigma, (21839), killed by full integration from raw data (1.06 +- 0.71; flyby of (1952) at 0.0002 au in August 2020). `noconv_force.py`: 71 belt objects that never joined their ground data (bad Gaia-only start orbit): from the MPC orbit all join, largest 3.5 sigma.
- **Limits:** outer belt 1 in 6,000 (was 6,600) and 11,000 (358P, same), weak gas 1 in 28 (was 38), whole belt the same within 3 percent. The conclusion stands, but only since today.
- Real controls: 36 objects with JPL A2 in the tables (all 36 pass the cuts); expected above 6.5 sigma with the new curve 6.9 (4 to 10), found 5. None above 10 sigma, so no real control for strong forces.
- 21:05 Sent to the coordinator: answer on the comet page, SLUG READY unknown-asteroids-seen-by-gaia (cleanverify exit 0, 1229-201319), three proposals: (A) density of implanted P/D types against Kuiper belt objects from the same masses (forecast 0.07 g/cm3 for 135 bodies above 60 km; C 0.04, S 0.06, M 0.11; `fc3.py`), (B) reality of DPAC's 718 moon candidates, (C) impacts on asteroids (`fcimp.py`: 0.2 to 3.5 events, advised against). My choice: A, then the life test of B.
- Running: `bin/cleanverify no-hidden-comets-in-main-belt` (data/solarsystem/hc/cv.log), density chain (`dens/chain.sh`). After `dens/chain.done`: dens_fit twins, flips, inject; only then write and run `open`.

## 2026-12-29 21:00 Goal A frozen (second question of the density work; no real density has been opened)
**Question.** Are the dark red P and D types of the belt bodies from beyond Neptune (Levison 2009, Vokrouhlicky 2016), judged by their mean density at equal size?
- **List:** `data/solarsystem/dens/pd_list.csv` (made by `data/solarsystem/dens/pdlist.py`): 135 bodies above 60 km, with class, scheme, technique, wavelength range of the class (SsODNet BFT) and albedo. 93 P, 24 X, 12 D, 6 Z;
  classes from Mahlke 107, Bus-DeMeo 23, Tholen 3, Bus 2; 112 from spectra, 23 from colours.
- **Albedo cut:** X counts as P when pV < 0.10, as M above. No X body above 60 km lies between 0.08 and 0.12, so any cut in that range gives the same list. Variant: spectra only (112), D and Z alone (18), P alone (93).
- **Model:** rho = rho100 (D/100 km)^beta with one beta for C and P/D, own rho100 and own scatter per group. Test quantity: ratio q = rho100(P/D) / rho100(C), both from the same mass solution, so that common errors of the masses drop out.
  Equal size: the same after weighting C to the size distribution of P/D, and separately in 60 to 100 km and 100 to 200 km. Sizes above 200 km are quoted only (most masses there are published).
- **Predictions at about 100 km.** From beyond Neptune and still as porous as there: 0.8 to 1.0 g/cm3. Measured references of the same size: Patroclus 0.81 +/- 0.16 (Berthier 2020), Eurybates 1.1 +/- 0.3 (Brown 2021), Hektor 1.0 +/- 0.3 but
  2.4 in other work (Marchis 2014; Lacerda & Jewitt 2007); Kuiper belt bodies below 400 km are mostly under 1 (Grundy 2019), models 0.5 to 0.8 (Bierson & Nimmo 2019). From the belt, made like the C types: about 1.5, so q = 1.
- **Decision:** "beyond Neptune, unchanged" if rho100(P/D) < 1.1 at 2 sigma and q < 0.8 at 3 sigma; "like the C types" if q lies within 0.9 to 1.1 with an error below 0.07. Anything between: report the number, no origin claim.
  Known in advance: the big P types (87) Sylvia and (107) Camilla have 1.3 to 1.4, so a value between is likely. Vernazza 2021 proposes that C types also come from beyond Neptune; q = 1 therefore does not prove a birth in the belt, it only says that both have the same make-up and pores.
- **Forecast:** error 0.067 for P/D and 0.037 for C, so q to about 0.05: 1.0 against 1.5 is 6 sigma apart. Twins with an injected mean of 1.0 and 1.5 must return these values before opening.

## 2026-12-29 21:05 Goal B, pilot plan (frozen before any test on the 718)
**Question.** How many of the 718 moon candidates of DR4 (`astrometric_satellite_detections`, 1,200 windows) are real?
- DPAC itself: 2,486 objects chosen at a false discovery rate of 75%, then 718 kept because period and wobble allow a density between 0.8 and 5.5. The false share after this second step is not given. Null used by DPAC: Gaussian noise with the formal random error; systematic part constant in a window.
- Earlier work on the 718 (searched 29 Dec 2026: arXiv, Zenodo, Skydex, web): Wasserbaech (Skydex, 28 Dec): 110 of 335 wobble periods match the spin, chance 26 to 36; Zenodo 25017481 (pole sign error in the model table); Mitra & Cao (Skydex); Jordan (Skydex: own search);
  Bobstefanik occultation forecast (Zenodo 25666383). Nobody measured how many are real.
- **Test 1, window:** same periodogram as Liberato 2026 (constant + sine, weights from the random error) on the published residual `al_orbit_residual`; null: transits exchanged as whole visits.
- **Test 2, whole mission:** a moon has ONE period and ONE orbit plane for 5.5 years. Four linear terms (sine and cosine along two axes fixed in space, amplitude in km at the distance of the asteroid, light time removed) fitted to ALL transits, period scanned finely around the published one
  (within its error and wider). Null: visits scrambled; planted moons with the published period and amplitude and random plane through the identical code, their own scrambled null included; the 13 known binaries as real controls.
- **False signal by shape:** the light centre of a long body moves with half the spin period (and with the spin period). Period of test 2 against the known spin; dependence on apparent size and phase angle.
- Sample: 50 drawn at random with a fixed seed, the 13 known binaries, and 100 asteroids that DPAC did not choose with the same number of transits and magnitude.

## 2026-12-29 21:15 Additions of the coordinator to both plans (written before any result of the pilot was read)
- **Comet page closed:** clean check exit 0, published by the coordinator (c785d60 and Flywheel).
- **Goal A:** open only if the twins return 0 for the slope and the planted P/D means of 1.0 and 1.5 come back. Report q first, then densities. Also q without the 10 bodies with the largest leverage.
- **Goal B, a steady period is no proof of a moon:** the light centre of an uneven turning body is as steady, at the spin period and at half of it. Objects that pass test 2 go into three groups: MOON (steady, period neither the spin nor half of it),
  SHAPE (steady, at the spin or half), UNDECIDED (steady, spin unknown, or period = spin so that a synchronous pair is possible). Handles for the undecided: a shape wobble grows with the phase angle and is limited by the size of the body, the wobble of a moon is not.
  Headline: share of MOON, with UNDECIDED as the range.
- **Stop rule after the pilot:** go on only if at least half of the 13 known binaries that DR4 can see at all come back AND the 100 asteroids not chosen by DPAC give a false share below 5%. Else write down why it cannot be done and stop.
- End product if it works: which of the 718 deserve telescope time, with period and the next occultation or light curve window where easy.

### 2026-12-29 21:15 Goal B, pilot: first results
- Data: `moon_get.py` takes all CCD rows of the 718 and 3,892 random asteroids from the bulk SsoObservation files (`moon/ccd.parquet`), averages per transit with weights of the random error (`moon/tr.parquet`); `moon_pilot.py prep` adds the distance from our joint fits (`trd.parquet`) and draws the sample (`sample.csv`, seed 718).
  Only about 75 transits per asteroid in 5.5 years (I had assumed 250), so the power is limited.
- First form of test 2 (free ellipse in space, 6 terms, noise fitted once; `pilot_0.csv`): blind, 6 to 250 h. Controls below p = 0.01: 2 of 100 (chance). Candidates 6 of 50. Planted moons of the published size 36 of 100 percent found.
- Second form (`moonlib.circ`): circular orbit, 200 poles, both senses; at the 25 best peaks the noise (jitter, cluster offset) is fitted anew with and without the orbit; the scrambled series get the same treatment. Clearly stronger.
- **Known pairs, blind, against the periods of the Johnston archive (photometry, independent):** (1770) 57.452 h against 57.456 (2.394 d); (1879) 47.843 against 47.83 +/- 0.02; (4337) 32.972 against 32.974; (31450) 53.485 against 53.47 +/- 0.07; (2871) 42.609 against 42.47 +/- 0.02
  (difference 0.14 h, the size of sidereal against synodic for this orbit, to be checked). Wrong or not found: 720, 1967 (33.13 against 63.1), 5232, 9069, 18301, 47171, 55637 (199 h), 134421 (period not measured). DPAC windows give 53.5 for (1770) and 56.6 for (31450): the whole mission gives the period 100 to 1,000 times more precisely.
- Our own residuals (joint fit with ground data) do not do better than the published ones, so the published ones are used: every step can be repeated from public tables.
- Running: `moon_pilot.py circ 0 1` (163 bodies, planted moons at 1.0 and 0.6 of the published size; for the known pairs 8 plants each of the wobble expected from separation and size ratio, to see which ones DR4 can see at all) -> `pilotc_0.csv`.
- Comparison of the 20:45 run of the comet page: exit 1 (archive 503), second run exit 0.
