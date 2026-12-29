# A dark companion that is too heavy for one body

![Left: light share of the companions of 294 red dwarfs against their mass if dark. Right: light share of the clearest case and of three control stars.](figure1.png)

*Left: every point is a companion more than 25 mas from its red dwarf. Grey ones shine, blue ones do not. Orange points give no light but are too heavy for one brown dwarf; the open circles show the least light that one star of that mass would give. Right: the star of this page, a twin system whose companion shines, and two single brown dwarfs, all measured with the same code.*

## Question

Below about 0.075 solar masses (79 Jupiter masses, M_J) a body cannot burn hydrogen. It is a brown dwarf and gives almost no light. In 2024 the famous brown dwarf Gl 229 B turned out to be two (arXiv:2410.11953): it was too heavy for its light. Can Gaia find such hidden pairs?

The wobble of a star gives the mass of its companion if the companion is dark. If this mass is well above 80 M_J, one body of that mass would be a star, and it would shine. No light then means more than one body.

## The clearest case

2MASS J16371189+6435475 (Gaia DR4 1635111852228375168, TIC 198238568) is a red dwarf of 0.18 solar masses, 29.5 parsecs away. We found no earlier text on it as of 29 December 2026 (searched by all names and by star number: Zenodo, Skydex, arXiv, Flywheel). We fitted its raw Gaia epochs (102 transits, 50 visits):

| Quantity | Value |
|---|---|
| Period | 1562.0 +- 1.5 days |
| Eccentricity | 0.304 +- 0.003 |
| Wobble | 24.25 +- 0.07 mas |
| Separation | 1.77 au, 60 mas |
| **Companion mass if dark** | **128.0 +- 0.5 (orbit) +- 2 (host mass, 3%) M_J** |
| **Light of the companion** | **-0.2 +- 0.7%, below 1.3% (95%)** |

- One star of this mass would give 25% of the light. A star 5% lighter and 0.3 mag fainter than expected would still give 14%.
- Two stars that make the same wobble would give at least 7%. This is excluded by 10 errors.
- Two stars need at least 157 M_J (140 with the lowest published limit for hydrogen burning, 70 M_J, arXiv:1703.05775). The companion has 128. So **at least one of its bodies is a brown dwarf**. Two equal bodies would have 64 M_J each.

The host mass comes from its infrared light (Mann et al. 2019). The true mass would have to be at least 45% higher to allow two stars. Both telescopes of Gaia give the same mass within 0.4 M_J.

**How the light was measured.** Gaia sends small raw images of every star. The orbit tells where the companion stands at every visit. We fit a second star image at that place in 67 visits after November 2014 and compare with 60 quiet stars on the same track. Two instrument effects had to be removed: images of the first weeks are too wide, and the focus drifts.

## The sample

We applied the same test to all 339 red dwarfs (absolute K magnitude 6.5 to 9.6) with a strong Gaia orbit and a separation above 25 mas. For 294 the light share is known to better than 3%.

- 174 companions shine. 120 do not.
- Dark companions are common up to 90 M_J. Above 80 M_J many are faint stars that the test cannot see. **None lies between 100 and 127 M_J.**
- Five are heavier and still dark (the mass errors in the table are rounded up, about 3% of the companion mass plus the orbit):

| Gaia DR4 | Distance [pc] | Period [d] | Mass if dark [M_J] | Light [%] | One star would give [%] |
|---|---|---|---|---|---|
| 1635111852228375168 | 29.5 | 1563 | 128 +- 4 | -0.2 +- 0.7 | 14 |
| 934727893136386432 | 95 | 2290 | 149 +- 8 | 2.2 +- 2.5 | 10 |
| 635130112940983552 | 32.9 | 2886 | 152 +- 7 | 0.9 +- 0.5 | 16 |
| 5775054193466881024 | 50.1 | 3406 | 163 +- 9 | 0.3 +- 0.7 | 16 |
| 2712873009702213632 | 63.9 | 1434 | 163 +- 5 | 1.8 +- 1.7 | 13 |

The last four are probably also pairs, but two very faint stars at the hydrogen limit can explain them. The periods of the third and fourth are longer than the data, so their masses are less safe than the errors say.

**How common?** Among companions whose bodies have about 60 to 82 M_J, 5 of 43 are close pairs: 12% (95% range 4 to 25%). In the field, 2.5% (+8.6, -1.6) of such objects are pairs closer than 1 au (arXiv:1008.3874). The number is higher here, but the ranges overlap. Our hidden pairs must be tighter still: the pair at 1637+6435 is stable only below about 0.26 au.

## What was fixed before, and what was not

- The first search looked for wobbles larger than any shining companion can make. Its rules were written down before the data were opened, but they forgot triples of three stars. The image test was added after that.
- The rule for the sample here was fixed before its images were loaded. It marked 21 companions, 16 of which shine clearly. We then added the condition "no light at 3 errors". The clearest case had already been found in the first search.
- The 232 lighter companions were added last, only for the count.

## What could still be wrong

- **A star plus a brown dwarf.** A star at the hydrogen limit would give about 1.5% of the light, close to our limit. So we claim one brown dwarf, not two.
- **A double host.** If the red dwarf were itself an equal close pair, the companion would have 156 M_J. It would still be a hidden pair, but the proof that one body is a brown dwarf would be weak. The colour speaks against it: BP-RP is 3.10, single stars of this brightness have 3.13 +- 0.18 and an equal pair would have 3.58. Only 1% of the comparison stars are that much too blue. A good spectrum would settle it.
- **One star of 0.12 solar masses hidden in dust.** The dust would send the light out again in the infrared. The colours are those of a plain red dwarf: 2MASS Ks 10.35, AllWISE W1 10.14, W2 9.95, W3 9.76. We see no excess out to 12 microns.
- **Infrared light of the companion itself.** It enters the host mass. From models we expect a few percent in the K band for two old brown dwarfs. 4% would lower the host mass by 2% and the companion by about 2 M_J, within the error. This is an estimate, not a measurement.
- **An exotic single body** of 0.12 solar masses, such as a cold white dwarf remnant, is not expected in a 4-year orbit.
- Gaia's velocities of this star have errors of 5 to 18 km/s and cannot test the predicted swing of 3.5 km/s.

## How to test it

- A high-resolution spectrograph would see the 3.5 km/s swing, and double lines if the host is a pair.
- Sharp infrared images (60 mas) would show the light of the pair itself.

## Files

`verify.py` repeats the orbit, the light share with 60 quiet stars and 3 controls from the public raw data, and all counts. `data/companions.csv` lists the 339 companions.
