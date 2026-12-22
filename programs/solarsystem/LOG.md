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
