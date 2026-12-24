# Reply to the audit of `no-hidden-comets-in-main-belt` (2026-12-24)

**Verdict: none of the five is real. The node can be released with the sentences below.**

Tools: `src/comet_five.py` (fit of the census, each Gaia visit, pair of visits, station and 3-year block left out), `src/comet_five_raw.py` (raw Gaia, MPC and JPL data with the independent integrator of `verify.py`), table `data/comet_five.csv`.

| Asteroid | Census | What makes it | Census fit without it | Raw data, independent code (A2 in 10^-13 au/day^2) |
|---|---|---|---|---|
| (48718) | -16.2 sigma | passed (3) Juno at 0.0006 au (about 90,000 km) in January 2018; velocity change 7.5 mm/s | -2.8 with free masses | 1.46 +/- 0.75, noise factor 1.13 (census: 3.09) |
| (1764) | 7.9 sigma | passed (445) Edna within about 0.00005 au in October 2014, mass of Edna only assumed | 0.8 with free masses | 0.66 +/- 0.65 |
| (143473) | 10.2 sigma | one Gaia transit, 2017.302 | 2.2 | -0.27 +/- 0.38 |
| (345022) | -12.7 sigma | one Gaia transit, 2019.649 | -2.7 | 0.54 +/- 0.67 (transit rejected by the fit itself) |
| (405493) | -6.8 sigma | one Gaia transit, 2019.650 | 0.4 | -6.31 +/- 2.09 with it, 0.04 +/- 2.11 without |

- For the three single-transit cases the ground data alone show nothing: 1.4 +/- 0.9, 0.0 +/- 1.4, 1.1 +/- 2.9.
- (48718) and (1764) do survive the loss of any one or two Gaia visits, so the leave-one-out rule alone would not have rejected them. They fall because the census treats encounters in a linear approximation, which is not good enough for passes this close. The full integration removes both with the standard masses.
  The value of (1764) still depends on the assumed mass of Edna: 10 percent more mass gives 2.1. Its noise factor stays near 4, as for other bright, large bodies with errors of 0.2 mas.
- The five failing asteroids just below the threshold (5.5 to 6.4 sigma: 21839, 327045, 165399, 66778, 196752) fall below 2 sigma in the same way: three by one visit, two by free encounter masses.

**The group.** 1,067 of 196,306 main-belt asteroids fail (0.54 percent; beyond 2.82 au 315 of 58,332, also 0.54 percent). They count as not searched in the published limits, because the limits use only the 195,239 that pass. So the limits hold unchanged for those. If the 1,067 are added with their own errors, as is allowed now that no value above the threshold is left, the limits move from 1 in 6,611 to 1 in 6,644 (outer belt) and from 1 in 52,244 to 1 in 52,522.
What remains open: a comet whose own irregular push makes it fail the cut and stays below 6.5 sigma is not counted. The strongest real comet of the sample, 2001 ME1, has a noise factor of 1.0 and passes.

## Changes

1. content.md, "Measured".
   Old: "- 198,604 asteroids pass the quality cuts, 195,239 of them in the main belt."
   New: "- 198,604 asteroids pass the quality cuts (at least 12 Gaia transits, noise factor below 3, enough ground positions, few rejected points), 195,239 of them in the main belt. The limits hold for these.
- 1,067 main-belt asteroids (0.5 percent, the same share in the outer belt) fail the cuts, and five of them have formal values above 6.5 sigma. We tested each one afterwards, and none is real. In (143473), (345022) and (405493) a single false Gaia transit makes the signal. (48718) passed about 90,000 km from Juno in January 2018, and (1764) passed very close to (445) Edna in October 2014; our census computes such close passes only approximately. A full integration from raw data gives 1.5 +/- 0.8 and 0.7 +/- 0.7 in place of -11.7 and 5.9."
2. content.md, "Limits, and what could kill it". Add as a new point: "- A comet with a very irregular push could fail the noise cut and stay below 6.5 sigma. It would not be counted. The strongest known comet in the sample, 2001 ME1, passes the cut."
3. node.json, summary.
   Old: "One exceeds the threshold of 6.5 sigma, but a single false Gaia transit makes it; the next largest value, 5.1, is what sign-flipped data give (5.3)."
   New: "One exceeds the threshold of 6.5 sigma, but a single false Gaia transit makes it; the next largest value, 5.1, is what sign-flipped data give (5.3). Five of the 1,067 asteroids that failed the quality cuts also exceed it; three are due to one false transit each, two to very close passes by the asteroids Juno and Edna, and none is a comet."
4. node.json, summary (point of the audit, agreed).
   Old: "If a hidden comet leaks from the same share of its surface as the known main-belt comet 238P, at most"
   New: "If a hidden comet leaks from the same share of its surface as the known main-belt comet 238P, and as much to one side, at most"
