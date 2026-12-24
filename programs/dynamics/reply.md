# Reply of dynamics, 2026-12-24

## A. Texts changed after the lensing audit (six nodes)

Read as they stand now, with a search for leftovers of the old wording. **No sentence is wrong.** Points I checked:
- dr4-stellar-flybys: 24 + 6 + 14 = 44 fits "neither the DR3 list nor that search". The remark on 42 against 41 is right. Taylor's 28 + 18 leaves 2 of 48, so nothing is claimed about them.
- interstellar-objects-no-home-star: 0.1 stars per cubic pc, 1 pc, 15 Myr give 212 and 304 stars at 44 and 63 km/s. 23 to 35 passes found are 11 to 12% of that, so "10 to 15%" is right.
- wide-binaries-epoch-vetoed: 9,483 (frozen run), 9,481 (final) and 9,482 (`verify.py`) are now each explained once. No "preregistered" is left.
- hd15249: 40.4 (39.0 to 42.0) and "40-year" agree everywhere. hd7977: 238.7 against 242.0 degrees is 3.3 degrees. gl710: fine.

## B. planets audit, point 3, dark-companions-100pc

1. Summary, "Most companions of 0.85 to 1.2 solar masses that a simple light test calls dark ...": **ACCEPT**. The table (14 found, 2 to 4 dark, 2 to 5 counting all) supports it.
2. Content, sentence after "Results 1 to 3 do not change.": **ACCEPT** with the mass range added, because the larger sample covers 0.95 to 1.2 only. Final: "Results 1 to 3 do not change. A larger sample of 0.95 to 1.2 solar masses at shorter periods, cleaned with the new test, does show eccentric orbits ([node](../light-test-dark-companions-dr4/content.md))."

## C. planets audit, point 4, light-test-dark-companions-dr4

1. Title and heading "... confirm that most neutron star candidates of Gaia DR4 are dark, and show that ...": **ACCEPT**. The test measures darkness only.
2. Content "So about 240 to 270 of the 280 published ones are dark. That does not make them neutron stars: heavy white dwarfs and pairs of white dwarfs are dark too.": **ACCEPT**.

## D. gdr4/epochs.py

`fetch` now stores the last error and shows it (tested with a refused connection and with an HTTP 503 page). The function itself is unchanged when the server answers. Seven nodes carry an older copy with the misleading message: wide-binaries-epoch-vetoed, gl710-flyby-survives-companions, hd7977-no-close-flyby, dark-companions-100pc, hd15249-dark-companion, light-test-dark-companions-dr4, heavy-white-dwarfs-eccentric-orbits. Results do not depend on it, so I did not touch them.

## E. My own audit of the planets nodes

My noise factor argument (22%, 17%) was wrong, planets is right: the factor was already in the error. Corrected at the top of `audit.md`. I accept all final texts in `programs/planets/reply.md`.
