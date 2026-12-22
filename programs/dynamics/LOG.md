# programs/dynamics log

## 2026-12-21
- Prior-art check. A is PARTLY TAKEN: RNAAS 10.3847/2515-5172/aeccdb (DR4, 27 vetted stars < 1 pc, Gl 710 at 0.0527 pc in 1.28 Myr).
  It leaves open: HD 7977 (closest published past flyby, 0.011 to 0.064 pc from DR3; DR4 single-star astrometry gives 0.62 pc but is
  perturbed by a companion, so centre-of-mass motion is needed), 440 unvetted candidates with G_RVS > 14, 3 million sources with
  astrometry missing from gaia_source, external velocities, completeness-corrected rate.
- B is PARTLY TAKEN: github connerkup/gaia-dr4-wide-binaries (Zenodo 24962685) unblinded DR4 on 2026-12-07 with catalogue vetoes only:
  low-acceleration gamma_g = 1.103 +0.030/-0.036, high-acceleration control 1.035, MOND QUMOND excluded at > 10 sigma.
  These numbers were seen before writing PREREG.md and must be disclosed there. Open: raw epoch data triple removal.
- TAP_SCHEMA queries on the archive are slow (20 s or more each): combine lookups in one query.
- pull_enc.py: DR4 stars with straight-line perihelion < 10 pc, 12 sky parts, output data/dynamics/enc_12_*.parquet.
- Synchronous TAP times out even for `select top 1`; async jobs take 5 to 30 s. Use tap_async only. CDS (SIMBAD, VizieR) served error pages this evening.
- galorb.py (numba integrator) passes its control: check_galorb.py reproduces the 5 closest RNAAS encounters (Gl 710 0.0525 pc at 1.279 Myr).
- HD 7977 (Gaia DR4 510911618569239040): raw epochs show acceleration (-0.510 +/- 0.027, -0.271 +/- 0.036) mas/yr^2, delta lnL 107 for
  2 parameters, seen in both fields of view, in both mission halves and with scan-angle harmonics. No DPAC NSS solution, no DR4 RV, no epoch RV.
  hd7977b.py marginalises the companion orbit with the Tycho-2 1991 position: perihelion 1.83 pc [1.21, 2.82] (90%), versus 0.011 to 0.064 pc
  published. Without Tycho-2 P(d < 0.1 pc) = 2.5e-4. Published RVs disagree (26.45, 26.76 Gaia; 29.93 Errmann 2020); not decisive.
  hd7977.py (plain rejection sampling) is the slow independent version, 4 accepted samples, 1.57 pc.
- HD 7977 stress tests done (false_acc.py, pma7977.py, hd7977_cover.py, hd7977b.py scenarios). 11 of 514 matched controls as accelerated, 7 of them DPAC binaries.
  Tycho-2 has 7% outliers at HD 7977's level, so results use an outlier mixture: P(<0.1 pc) 2e-5, P(<0.5 pc) 4e-4; without Tycho-2 5e-4 and 1.5%.
  Prior art: Taylor RNAAS and Zenodo 24885341 used catalogue values only. Node: nodes/hd7977-no-close-flyby (verify.py passes; tag_ids empty).
- cdnraw.py: raw golden-sample epochs for G < 16 by page reads (552 stars in 132 s). DataLink is overloaded (17 s for one star), avoid it.
- Encounter list (enc_mc.py, enc_mc.parquet): among clean astrometry nothing beats Gl 710 (0.053 pc). NSS stars: nothing below 0.17 pc.
- Epoch audit of 145 encounter candidates finished (enc_ep_0..3.parquet). 20 have no clean transit at all (every transit flagged multipeak or blended): their
  parallaxes of 20 to 100 mas and huge RVs are blends, including the apparent 0.053 pc entry 3329095675885685760. Accelerations of Ross 248, Proxima and
  5254061535106490112 agree with perspective acceleration. New: 1952802469918554368 (7 pc, perihelion 0.57 pc) accelerates at 5.6 sigma, too little to change its encounter
  at 82 kyr; not in DPAC NSS; useful to programs/planets. Conclusion for A: Gl 710 (0.0525 pc) stays the closest confirmed encounter; HD 7977 is out.
- Part B. mlr.py: masses calibrated on 387 DR4 resolved-pair orbits (median total-mass residual -0.002). wb_mock.py: 40 universes per case; every truth recovered, largest bias -0.05.
- epveto.py: acceleration, periodogram and scatter statistics from raw epochs. epinj.py: companions injected in real scanning sequences. Efficiency at 1% false alarm per
  statistic: 99% at P = 1e3 d, 91% at 1e4 d, 37% at 1e5 d, 5% at 1e6 d. Companions with P of 100 to 3000 yr survive any DR4 epoch veto and must be modelled.
- wbtrip.py: residual-triple templates from surviving injections; wb_mock2.py: end-to-end mocks with laws that differ from the template law.
- Archive ranges are aborted when dense: star part 224 split to 1536, faint third stars in 192 parts, resolved pairs in 12.
- 2026-12-21 23:52 PREREG.md frozen, hashes in PREREG.sha256 (PREREG 22fb7fc09ca07632). wb_run.py unseal is run after this line.
- UNSEALED (data/dynamics/wb_result.txt, wb_result.json). Primary C2, 9483 pairs: A = 0.20 [0.08, 0.30]; preregistered error 0.19. MOND-like boost (A = 1) excluded at 4.2 sigma,
  Newton 1.05 sigma away. gamma per bin (low to high g): 1.06(5) 0.96(5) 0.97(5) 0.96(3) 0.98(3). A(C1) = 0.11, A(C3) = 0.17: no dose response. Rejected pairs f = 0.94 against 0.27.
  Lesson: assuming log-uniform semi-major axes (beta = 0) lowers every gamma by 0.03 to 0.10. Everything after this line is post hoc.
- Post hoc (wb_posthoc.py, wb_rv.py): bootstrap sigma(A) = 0.12, max of 240 is 0.53. Lowest bin split in three: 1.06, 1.10, 1.04. Chance fraction 0 to 0.03: A 0.14 to 0.22.
  x > 1.6 in the lowest bin: 4.5% of accepted, 22% of rejected pairs; median x 0.587 against 0.739. RV component: gamma_RV 2.4 [1.8, 3.1] for g < 10^-9.5 but equal to
  RV errors 4% too small (k = 1.04 [0.97, 1.12]) and unstable with noise level and outlier width. Inconclusive, not evidence for a boost.
- Node nodes/wide-binaries-epoch-vetoed complete; verify.py passes (refit, 60 pairs from the archive, 24 stars from raw epochs). tag_ids empty.
- Next: Gl 710 (4270814637616488064) with the HD 7977 method: perihelion marginalised over an unseen companion, epochs plus Hipparcos.
- Gl 710 done (flyby.py, gl710.py, gl710_field.py, flyby_cover.py): single star 0.0528 pc; with a 35% companion prior P(<0.1 pc) = 0.983, P(<0.06) = 0.975; worst case (companion certain) median 0.106 pc.
  Coverage 46/65/88% for well-sampled systems (121 of 200). Node nodes/gl710-flyby-survives-companions, verify.py passes. First coverage attempt was wrong (true motions drawn too small), fixed.
  Archive notes: anonymous TAP truncates at 50,000 rows without a message; sky joins are aborted, use a union of constant cones.

# Round 2 (started 2026-12-22)
- DEFECT FOUND in a round 1 input: `data/dynamics/wb/rpair_12_007.parquet` had exactly 50,000 rows, the silent anonymous limit. The DPAC resolved-pair veto of the
  wide-binary sample therefore missed 95% of base pixel 7 (true count 294,894). Repaired with `rpairfix.py` (split into 58 slices, none truncated). Effect: 7 of 15,752 pairs should
  have been vetoed, 2 of 9,483 in the primary sample, 0 in the lowest-acceleration bin. Primary A = 0.196 [0.082, 0.300] against 0.196 [0.081, 0.300] as published. The node package was
  not touched (`pairs.csv.gz` still holds those 7 pairs; flags in `data/dynamics/rpairfix/bad.npy`). All other pulls were checked: no other file reaches 50,000 rows.
- Services: CDS VizieR and SIMBAD down; the VizieR mirror at vizier.cfa.harvard.edu works. Zenodo refuses this network ("unusual traffic"), so the DR4 list of
  RNAAS 10.3847/2515-5172/aeccdb (Zenodo 24853229) could not be read; its text was.
- Wide-binary node repaired on the coordinator's request: 7 pairs removed from `pairs.csv.gz` (15,745 left; 15,662 with epochs; 9,481 in C2), counts and correction note in `content.md`, `verify.py` rerun. A = 0.196 +/- 0.19, boost excluded at 4.3 sigma.
- PRIORITY CHANGE from the coordinator: item A (HD 7977 companion imaged by Gaia at 224 mas, PA 241), item B (all-sky dark companions from accelerations plus residual images), then flyby census, then interstellar objects.
- Census findings so far: beyond G_RVS = 14 more than 80% of the sub-parsec "encounters" have |RV| > 200 km/s, none of the bright ones do. Unselected DR4 stars (184,400, `rvcal.py`) have |RV| > 300 km/s in 14% of cases at S/N < 1,
  1% at S/N 1.5 to 2 and 0.02% above S/N 10, so wrong velocities (flat over +-900 km/s) make most faint "encounters". To be turned into a per-star reliability.
- Residual images: DataLink gives 0.2 images/s, sparse reads of the bulk files (`resbulk.py`) about 20/s. An image exists only if SEAPipe found no companion, so a missing image is not evidence of darkness (arXiv:2612.03891). Flux unit is electrons per second.
- HD 7977 companion CONFIRMED in the raw 2D windows (`epimg_get.py` bulk EPOCH_IMAGE, `epimg_fit.py`, line-spread function learned from 160 matched stars): delta chi2 7,000; X -196.3, Y -121.1 mas at J2017.5 (sep 231, PA 238.3), flux ratio 0.0146
  (dG 4.59, before injection calibration), both fields of view agree within 2 mas. Relative motion -5.6 +/- 0.8, -0.1 +/- 1.0 mas/yr (delta chi2 100 over static). Injection calibration running: `epimg_inj.py` -> `data/dynamics/epimg_inj.csv`.
- Fast routes found: bulk Non-single_stars tables mirrored in `data/dynamics/nssbulk/` (3,365,947 accelerations, `nssbulk.py`, under 1 minute); EpochImageGoldenSample sparse reads 157 stars in 49 s; residual-image index `data/dynamics/resimg_index.parquet` (7,036,695 images).
- Kaib and Raymond (PSJ 10.3847/PSJ/ae7a65 = arXiv:2606.25069): "Our LPC analysis predicts that the upcoming Gaia data release will favor an HD 7977 impact parameter of ~6000-10,000 au."
- HD 7977 posterior with the companion located (`hd7977c.py`): with position, motion, flux (M2 = 0.46 from the light), epochs: d = 2.45 pc [1.82, 3.13] without Tycho-2, 2.44 [1.80, 3.17] with it. Without the imaged motion: 1.79 [1.18, 6.49] with Tycho-2,
  4.96 [1.78, 7.59] without, which reproduces the coordinator's independent numbers. So the round 1 interval was too tight because the period prior plus Tycho-2 did the work; the imaged motion now replaces both. P(<0.5 pc) between 0 and 0.3% in all variants. Numbers use uncalibrated image errors; final run after `epimg_inj.py`.
- Item B plan: volume-limited sample (all G < 13, parallax > 10 mas, `data/dynamics/vol/`), raw epochs for all (`cdnraw.py`), own 5/7/9-parameter fits, orbit posterior with 4 Thiele-Innes linear parameters giving the companion mass as if dark,
  residual image to exclude a normal star at the implied place. HD 7977 itself is absent from nss_acceleration_astro, whose accelerations stop near 1 AU/yr^2, so the DPAC list alone is not complete for this purpose.
- HD 7977 DONE (verify.py rerunning -> data/dynamics/verify7977.out). Final: d = 2.52 [1.87, 3.35] pc Gaia only, 2.49 [1.95, 3.10] with Tycho-2; companion 231 mas, PA 238, dG 4.6, 0.46 Msun, shares the parallax (-1.6 +/- 2.7 mas against -13.3 for a background star, `epimg_plx.py`);
  0 of 299 matched single stars show such a source (`killtest.py`). Node rewritten, old 1.8 pc [1.2, 2.8] marked superseded, Kaib and Raymond quoted, Taylor credited. Trap avoided: "small relative motion" does not exclude a background star here because HD 7977 itself hardly moves.
- Residual-image fluxes are not calibrated: apertures of 90 and 180 mas radius hold a median 0.12 and 0.24 of the catalogued flux of 695 known neighbours (`imgcal.py`), positions good to a few mas. Use the raw windows (`epimg_fit.py`) for fluxes.
- Item B status: volume sample = 83,211 stars (G < 13, parallax > 10 mas, S/N > 10). `volfit.py` (5/7/9-parameter fits, `vol/fits.parquet`) done for 39,913, rest running in `run_vol.sh`. Image detection limit from 910 quiet stars (`dark_ctrl.py`, `vol/ctrl.npz`): dG 6.0 at 90 mas, 6.4 at 120, 7.8 at 200, 9.5 at 300.
  `dark.py infer` = marginal posterior for slow accelerations (dark against normal-star light with the image); `tiorb.py` = period profile for curved paths. Lesson from HD 159062 and 12 Psc (known 0.6 Msun white dwarfs): with accelerations near 0.005 AU/yr^2 the epochs alone allow 0.02 to 3 Msun,
  so slow white dwarfs cannot be proven dark from Gaia alone; a 10 Msun black hole gives at least 0.17 AU/yr^2 up to P = 100 yr and can.
- Census: per-star velocity reliability done (`rvrel.py` -> `census_preal.parquet`). Of 492 DR4 stars with single-star median below 1 pc, 147.5 +- small are expected to have a right velocity (134 with P > 0.9, 24 between, 334 below 0.1); of the 411 with G_RVS > 14 or no G_RVS, 83.
- Item B, first 39,913 volume stars: `tiorb.py` ran on 4,455 accelerating stars, 2,072 orbit-like, 22 with A_lo > 0.5 (A = a_phot/plx/P^(2/3) = M2/(M1+M2)^(2/3) if dark; 7 of the 22 are parallax aliases at P = 1 yr). The one that allows P > 10 yr and M2 up to 40 Msun, 2967108307393042048,
  is REJECTED: its epoch velocities scatter by 4 to 5 km/s within hours (2015.40, 2018.50) and its residual image shows light along the pull, so it is a blend with an inner binary. Clean, no-light cases with P < 10 yr (3445563949018152576, 2317008279211780480, 899870900634979968, 1522039450816350336, 2897454348851010944, 2639991331699321472)
  already have DPAC orbits and masses.
- NEW LINE (bold, 2026-12-22): black holes with periods of about 8 to 60 yr. All published DR4 black hole lists come from closed orbits; Cetin (arXiv:2612.02630) proposed a partial-orbit search, forecast 10 to 1,000 systems, and has not published a result. `NssAccelerationAstro` (3.37M stars, local) gives acceleration a and jerk j;
  F = (a/plx) P^(4/3) / 4 pi^2 with P = 2 pi a/j estimates A. Plan: `bhwide.py` takes stars with large a/plx and F > 1, fetches raw epochs, fits full orbits and minimises A over all orbits within delta chi2 = 9. Contaminants (light, white dwarfs, neutron stars) have A < 1.0.
- `volfit.py` finished: 82,426 of 83,211 volume stars fitted. `bhwide.py` + `bhmock.py` built. First injections (400 per kind, plx 0.5 to 10 mas): cut a/plx > 0.3 AU/yr^2 and F > 1 keeps 51 to 62% of 5 to 20 Msun black holes with P 8 to 40 yr but 0.8% of normal binaries and 2% of triples;
  after the orbit fit A_min > 1 keeps 100/91/45/17/15% of selected black holes at P 5-8/8-12/12-20/20-40/40-100 yr and 0 of 12 contaminants. FROZEN cut (before looking at any real fit): candidate = A_min > 1.0 (delta chi2 = 9), then velocity, light and residual-image tests.
- Running: `run_bhw.sh` (fetch 24,527 selected stars, `bhwide.py fit 4`, then `tiorb.py 4` for the new volume stars). New generic tool `bulkrows.py`: sparse rows by source_id from any bulk product (GaiaSourceWithRv, RvsEpochParametersSingle, GaiaSource), replaces the slow TAP and DataLink.
- `joint.py` = joint fit of raw transits and Gaia epoch velocities with f = a_phot/a_1 free (f = 1 only if the companion emits no light): a direct darkness test. First results: 2639991331699321472 (G 9.7 M dwarf, 33 pc) P = 6.94 yr, f = 0.995 [0.975, 1], M2 = 0.94 Msun (DPAC `nss_masses` says 0.60 from a different orbit);
  3445563949018152576 P = 8.3 yr, f = 0.96 [0.84, 1.0], M2 = 0.76. `joint_run.py vol 1` runs it on 111 volume stars with A_lo > 0.4 (`vol/joint.parquet`).
