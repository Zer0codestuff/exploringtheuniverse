# Program `life`: signs of life or technology in public data

Rules: `AGENTS.md` plus the stricter evidence rules of this program: never claim life or technology; state the anomaly, its significance
after the look-elsewhere effect, the natural explanations tested and those still open. Freeze selection and statistic before looking at a
ranked list. Report a serious candidate to the coordinator at once.

## 2026-12-23 Phase 1: what exists already

The field was combed in December 2026 by several AI-run repositories. They are not peer reviewed, but the same data must not be done again
at the same depth. Copies of their ledgers: `data/life/ext/` (git-ignored).
- `rpinho/aliens` (45 releases, 112 small studies): laser lines in 1.0 M single DESI DR1 exposures (236,840 stars), GALAH fission products,
  industrial gases in 323 JWST spectra, Dyson 100 pc FGK, deep dimmers in ZTF and Gaia DR4 VariSummary, Enceladus INMS, Mars methane, Venus
  phosphine, Titan, K2-18 b / TOI-270 d / LHS 1140 b, POSS transients, Hephaistos in SPHEREx, asteroid colours and glints.
- `CharlesCNorton/seti-tools` (about 100 approaches): laser lines in HARPS, ESPRESSO, UVES, FEROS, SOPHIE, APOGEE, GALAH, LAMOST MRS, CARMENES and
  Gaia RVS (2363 FGK stars within 75 pc), industrial gases, cold shells, clockwork flares, transit shapes, short-lived elements.
- `jonathanmaxberman/seti-public` (10 searches): Gaia DR4 epoch RVS laser lines for 1711 stars of the Earth transit zone, CCD spike flags for 44,112
  stars within 50 pc, IR-only steps, NEO kicks, Hephaistos co-motion.
- `Skitourer/gaia-technosignatures`: planned, in progress: DR4 epoch photometry plus WISE, SN 1987A ellipsoid.
- Journals: Project Hephaistos IV (arXiv:2607.09460, JWST: candidates D and E are background galaxies), archival diagnostics (2607.03619: A, B, C, G,
  H, J contaminated); K2-18 b DMS not significant in joint reanalyses (2501.18477, 2505.13407); HARPS laser search, 2821 stars (2508.08628);
  Keck laser search, 5600 stars (1704.02535). DPAC treats emission lines only for G_RVS < 13 and natural lines (2612.06096).

### Ranked table

FA = expected false alarms after the planned vetoes. Rank = decisive answer x importance x novelty.

| # | Search | Positive | Natural imitators | Positive control | FA | Sample against earlier | Done with same data? | Hours |
|---|---|---|---|---|---|---|---|---|
| 1 | Unresolved emission line in all 250 M combined RVS spectra, then in the single visits | one line, as narrow as the instrument, fixed wavelength, every visit, zero offset from the star | cosmic rays, neighbours' emission lines, Ca II, Paschen, N I, [Fe II] cores, background galaxies | injection into spectra; natural narrow lines; background galaxies | below 1 per 1e11 trials (empirical scatter in the error array, epoch test) | 250 M stars against 0.24 M (DESI): 1000 times | only 2363 + 1711 stars | 15 |
| 2 | Common wavelength: stack of all line peaks and dips in the frames of the Sun, the star and the Galaxy | excess of emission peaks at one wavelength without a natural line | natural lines (star frame), detector (barycentric frame) | Ca II, DIB 862 nm | set by the dips | first of its kind | no | 3 after 1 |
| 3 | Pulsed or part-time lines: 9 TB of epoch RVS spectra of bright stars | line in at least 2 visits, absent in the mean | cosmic rays, flares, neighbours | injection | about 1 | 100 to 1000 times | 1711 stars | 40 |
| 4 | Grey missing light: DR4 distance + spectrum against brightness, with WISE heat | main-sequence star, too faint by the same factor in all colours, with matching waste heat | wrong parallax, binaries, metal-poor stars, edge-on discs, background galaxies | edge-on discs, injected swarms | many (background galaxies) | 10 times Suazo et al. | planned by others | 20 |
| 5 | Neighbouring dimmers: deep aperiodic dips in DR4 photometry, clustering in space | group of KIC 8462852-like stars away from young regions | young stars, dust clouds, crowding | Orion, Taurus dippers | many | 400 M stars | partly (rpinho, VariSummary) | 20 |
| 6 | SETI ellipsoid with DR4 epoch photometry | flash or line at the predicted time | flares | off-time | near chance | small | planned by others | 10 |
| 7 | Joint retrieval of all temperate JWST planets | same biological molecule in many planets, others absent | methane, haze, detector offsets | WASP-39 b | about 5 percent | 6 planets | partly | 60, not decisive with public noise |
| 8 | Vanished or new stars in Gaia visits | star absent in later visits, present before | long-period and cataclysmic variables, crossmatch errors | novae | high | 2.8 G sources | rpinho partly | 20 |
| 9 | Enceladus, Mars | complex organics | abiotic chemistry | none | not decisive | same data | yes | 40 |
| 10 | White dwarfs with industrial element patterns | alloys or refined elements | natural differentiation | core-rich debris | high | about 1000 stars | GALAH and PEWDD partly | 15 |
| 11 | Earth transit zone in radio data | narrow drifting line | interference | Voyager 1 | high | few stars observed | yes | 30 |
| 12 | Waste heat, dimming, missing light against position in the Galaxy | patch or front | dust, scanning law, metallicity gradient | open clusters | systematics limited | large | no | 30, needs 4 or 5 |

Decision: 1, then 2 (free by-product), then 3. Reasons: Gaia sees no sky lines, which dominate the ground-based searches; the error array
of the combined spectra is the measured scatter between CCD exposures, so one cosmic ray cannot give a high signal to noise; the wavelength of a line
in a slitless spectrum shifts by 0.146 km/s per mas of offset along the scan, so the visits locate the emitter relative to the star.

### Facts about the RVS data (Sartoretti et al. 2026, arXiv:2612.05093, checked on the files)
- `Gaia/gdr4/Spectroscopy/RvsMeanSpectrum/`: 6535 files, 1.77 TB, 250,022,156 spectra, 961 bins of 0.025 nm (846 to 870 nm), about 45,000 spectra a file.
  Stream speed 115 MB/s, decoding 0.5 s a file: 5 hours in all.
- Combined spectra are in the frame of the star (`combination_method` 2: one constant shift; 1, brighter than G_RVS 12: shift of each visit;
  0, emission-line stars: none). Mean, not median, of the CCD spectra. `flux_error` = scatter / sqrt(n) for each bin.
- Not covered: sources with one visit, assumed SB2 stars, stars without spectrum.
- Epoch spectra (barycentric frame): DataLink for all, bulk only for the golden sample (9 TB).

## 2026-12-23 Search 1: laser lines in all combined RVS spectra

Code (`programs/life/src/`): `rvsio.py` (read files), `linefind.py` (statistic), `mkbasis.py` (stellar basis), `stream.py` (full stream), `inject.py`
(injection), `devtrain.py`. Development set: every 100th file (65 files, `R.files().dev`); eleven of them kept in `data/life/raw`.
- Basis: 40 components from a clipped PCA of 72,163 development spectra with S/N > 25, plus 12 smooth cosines. Residual scatter of the training spectra
  is 0.95 to 0.97 times the published error up to S/N 200, so nearly all structure is described.
- Development result (380,000 spectra): the statistic behaves like Gaussian noise. Above 7 sigma 43 peaks and 180 dips. By eye the
  peaks are Ca II cores and known-type emission in stars with S/N > 25, or spectra with fewer than 12 CCD spectra; not yet checked one by one.

### FROZEN 2026-12-23 15:02, before any file outside the development set was read
(written to this log in the command that then started the stream; the times first noted here, 15:05 and 15:06, were guesses and are corrected from the file times)
- L1 selection: emission peak with S3 >= 7 (S3 = matched filter with the instrument width, 3 bins), S3 > S1 (not a single bin) and S3 > S8 (not
  broad), at least 12 CCD spectra, not `is_contaminated`.
- L2 natural lines: in the frame of the star, any peak within 3 bins (0.075 nm) of a wavelength where the peaks of all stars pile up, or of a listed line
  (Ca II triplet, Paschen, N I, Fe II, [Fe II], O I, He I, C I, Mg I), is natural.
- L3 visits: amplitude at the fixed wavelength in each epoch spectrum. Both random halves of the visits above 3.5 sigma, amplitude not carried by one
  or two visits (sum without the two strongest above 5 sigma), offset of the emitter from the star (from wavelength against scan angle, 0.146 km/s per
  mas) compatible with zero.
- Null: dips passing the same rule (sign reversed), and random wavelengths in the epoch test.
- Injection (`inject.py`, development files): lines of expected S 12 pass L1 in 90 percent, of 15 in 95 percent. The template fit costs 1.8 sigma. S 9 passes in 54 percent.

### Stream (started 15:02:26, about 3.9 s per file, 7 hours)
`stream.py k 3` for k = 0, 1, 2, detached, resumable: a file is done when it is in a `out/stack/*.npz` list and has `out/star/<file>.parquet`. Restart with
`programs/life/src/run_stream.sh`. Output in `data/life/out/`: `star` (every star: S/N, chi square, strongest peak and dip with bin and width, magnitude, template
temperature, 52 coefficients when S/N > 10), `peak` (all |S| >= 4.5), `spec` (full spectra of |S| >= 6 or chi square > 1.6 at S/N > 3, and a random 1 in 2000),
`stack` (weighted residual sums: A[class, frame star/Sun, (wr, w, emission count, absorption count), bin], class = (teff bin x 2 + giant) x 5 + S/N bin;
B[HEALPix level 4 cell, velocity valid/invalid, (wr, w), bin] in the frame of the Sun).
- 15:23 the shared 18 GB memory slice overflowed; the kernel killed worker 2 and the epoch collector. Memory per worker cut from 3 to 1.6 GB (chunks of 5000 spectra, one file
  waiting). Restarted 15:27. After any stop: `programs/life/src/run_stream.sh` (three workers) and `programs/life/src/run_epget.sh` (epoch spectra of lone peaks). Logs `data/life/log/`.

### First look at 325 of 6535 files (after the freeze; the L1 rule is unchanged)
- L1: 486 peaks, 1613 dips. Most faint "lone" peaks are broken spectra: in a section of the spectrum one badly deblended CCD exposure dominates (flux = error, both tens of times
  too large), and the good bins between look like structure. Quality cut added after the look, same for peaks and dips (`vet.py`): 90th/10th percentile of the error within
  +-20 bins < 1.8, and fewer than 3 percent of the bins with an error off the median by more than a factor 2.5. Bins below 846.5 and above 869.7 nm dropped (edge defects).
- Velocities near +-600 to 980 km/s flagged invalid: the DR4 velocity code locks its Ca II absorption template onto Ca II EMISSION one gap away. `vet.py` finds the triplet at free velocity (`vtri`):
  these are emission-line stars (young accreting stars, cataclysmic and symbiotic stars) fainter than the G_RVS 13 limit of the DPAC emission-line module. By-product catalogue.
- `lone()` = good peaks of stars without the triplet and more than 0.08 nm from a listed line. The list in `natural.py` has more lines (Fe I, Ti I, S I, Si I, Cs I) than the frozen text; the peaks it removes
  must be looked at separately before any limit is quoted.
- Narrow common features in cool, hot and B stars: 868.42 nm in late B stars (emission, 1 to 3 percent), 848.65 nm in two cool stars in Carina, 850.28 nm absorption in O stars (C III).
- Stack of residuals in the frame of the Sun shows the interstellar band at 862.3 nm at a depth of 0.002 with noise 1e-4 after 240 files: the full stack reaches about 2e-5, good for unknown weak bands.
- Epoch spectra: DataLink was failing at 15:15 (errors 500). The bulk golden sample has them for stars up to about G 16 (`gsget.py`, 2.5 s per star by row group). `eptest.py` runs the L3 test.
- Transmitter model (`limits.py`): RVS collecting area 0.34 m2 from the zero point; a line of expected S 12 at G_RVS 14 with 60 CCD spectra is 4.9e-18 W/m2, that is 0.44 MW through a
  diffraction-limited 10 m mirror at 100 pc.
- Memory: arrow and malloc fragmentation grew the workers to 2.5 GB; now memory is returned after each file, cap 3.5 GB, stacks written every 15 files. Restarted 15:41.
- A real narrow line is not eaten by the cosmic-ray cleaning: in 109 strong natural peaks the number of CCD spectra in the core is 0.99 (minimum 0.91) of that beside the line.
- `power.py` (needs `data/life/plx.parquet`: 19.4 M stars with valid velocity and parallax > 1 mas from the bulk file): median power that would have been seen (S 12, 10 m mirror): 22 kW within 25 pc,
  78 kW at 25 to 50 pc, 0.27 MW at 50 to 100 pc, 1 MW at 100 to 200 pc, 5 MW at 200 to 500 pc, 20 MW at 500 to 1000 pc (from 1/15 of the data).
- `faint.py`: lone faint peaks with the visit test. In 476 files about 15, nearly all with S 7.0 to 7.7 and 17 to 42 CCD spectra: tails of the small-number statistic, to be compared with the dips.

## 2026-12-23 Search 3: narrow lines in single visits (part-time or pulsed lines)
`epstream.py`: 8.9 TB, 30,735 bulk files of epoch RVS spectra (golden sample), 1.4 billion visits. Template = clipped mean of all visits of the star. Development: 20 files (every 200th file, `dev`),
22,703 stars, 862,676 visits: the known signal is recovered (flares of red dwarfs in Ca II, variable emission stars). Isolated peaks above 6: one per 1200 visits, mostly residual cosmic
rays (704 emission against 73 absorption in quiet stars), so one visit alone can never be evidence.
### FROZEN 2026-12-23 before the other files were read
- A signal of interest: at least 3 visits of a star with S3 >= 6 at the same wavelength (within 1 bin, frame of the Sun), S3 above S1 and S8 in most of them, on at least 2 different days,
  away from listed lines (0.12 nm), in a star where fewer than 30 percent of the peaks lie at listed lines, not contaminated.
- Two such visits: list only; about 20 to 50 chance pairs of cosmic rays are expected in 30 M stars. Null: the same rule for dips, and pairs at shuffled wavelengths.
- Starts by itself when search 1 is DONE (`run_epstream.sh`, about 24 hours). Output `data/life/epout/`.

## Side project A: unknown weak interstellar bands (from the same stream)
- `dib.py`: residual stacks per sky cell in the frame of the Sun, regressed on the depth of the 862.3 nm band. `dibfit.py`: undoes the ripples that the template projection makes from a real band
  (s = M t). Test with 535 of 6535 files: the inversion returns the known 862.3 nm band AND the broad weak 864.8 nm band, which was not put in (only its window was allowed). Two halves of
  the sky agree to 0.036 on a scale where 862.3 nm has depth 2.0. Repeatable structure of 0.1 to 0.3 remains elsewhere (sharp dips near 846.6, 847.4, 853.3, 857.5, 858.2 nm): unknown bands, or stellar
  lines whose strength follows the dust (metal-rich stars at low latitude). To decide with the full data: hot stars alone, star frame against Sun frame, invert M for the whole range.
## Side project B: emission-line stars fainter than the DPAC limit
- Ca II triplet emission found at free velocity (`vet.py`, `ztri`, `vtri`); DR4 lists such stars with invalid velocities of 600 to 980 km/s. DPAC detects emission lines only for G_RVS < 13 (2612.06096).

## What to do on a restart
1. `tail -n1 data/life/log/s?.log` (search 1), `data/life/log/e?.log` (search 3), `data/life/log/epget.log` (epoch spectra). If nothing runs: `run_stream.sh`, `run_epget.sh`, `run_epstream.sh` in `programs/life/src/`.
2. When the three `s?.log` end with DONE: `vet.py`, `faint.py`, `eptest.py`, `power.py`, `dib.py`, `dibfit.py`.
3. Then: pile-up of L1 peaks per wavelength and temperature (rule L2), limits by dips, scan-angle offsets for survivors, node `laser-lines-250-million-stars`.
