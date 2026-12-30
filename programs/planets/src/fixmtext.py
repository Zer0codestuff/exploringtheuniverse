import json; N = 'nodes/giants-around-smallest-stars/'; t = open(N + 'content.md').read()
def r(a, b, n=1):
    global t; assert t.count(a) == n, (t.count(a), a); t = t.replace(a, b)
r("![Planets and rates](figure1.png)", """**Correction of 29 December 2026.** The first version divided the planets by all 2727 stars. In 372 of them (11% of the small stars, 16% of the larger ones) another companion or an unexplained signal hides any planet, and our injected planets were never placed in such stars. They no longer count, so every rate is 11 to 24% higher than before: 1.48% is now 1.65% for the smallest stars, 0.71% is now 0.84% for the larger ones. No planet was added or removed and the conclusion stands, but the hint of a rise towards small stars is a little weaker (ratio 2.0 instead of 2.1). We also added a check on known planets that the first version lacked.

![Planets and rates](figure1.png)""")
r("Fraction of stars with a planet of period 100 to 1400 days:", "Fraction of stars **without another signal** that have a planet of period 100 to 1400 days:")
r("| Stellar mass (Sun) | Stars |", "| Stellar mass (Sun) | Stars searched to the end |")
r("| 0.075 to 0.2 | 915 | 8 found, **1.48%** (1.03 to 2.06) | 3 found, **0.35%** (0.19 to 0.59) |", "| 0.075 to 0.2 | 823 | 8 found, **1.65%** (1.14 to 2.29) | 3 found, **0.40%** (0.22 to 0.66) |")
r("| 0.2 to 0.66 | 1812 | 7 found, **0.71%** (0.48 to 1.00) | 8 found, **0.47%** (0.32 to 0.65) |", "| 0.2 to 0.66 | 1532 | 7 found, **0.84%** (0.56 to 1.19) | 8 found, **0.55%** (0.38 to 0.77) |")
r("| All | 2727 | 15 found, 0.97% (0.74 to 1.24) | 11 found, 0.42% (0.31 to 0.56) |", """| All | 2355 | 15 found, 1.12% (0.86 to 1.43) | 11 found, 0.49% (0.36 to 0.65) |

Divided by every star of the sample, the numbers are 1.48% and 0.71% (0.3 to 3 Jupiter masses) and 0.35% and 0.47% (1 to 13). Those are lower limits, because they assume that no star with another companion has such a planet.
""")
r("the smallest stars have 2.1 times the rate of larger ones (95% range 0.77 to 5.9). Equal rates give such an excess with probability 0.12, so we do not claim a rise. A drop of more than 23% is excluded at 97.5%.", "the smallest stars have 2.0 times the rate of larger ones (95% range 0.72 to 5.5). Equal rates give such an excess with probability 0.14, so we do not claim a rise. A drop of more than 28% is excluded at 97.5%.")
r("ratio 0.76 (0.18 to 2.5).", "ratio 0.72 (0.17 to 2.4).")
r("GJ 11758 b appears new", "GJ 11758 b appears new")
r("With S above 30 the 0.3 to 3 rates become 1.81% (1.26 to 2.52) and 0.49% (0.29 to 0.77).", "With S above 30 the 0.3 to 3 rates become 2.02% (1.40 to 2.80) and 0.58% (0.35 to 0.92).")
r("- **No image cut and no window cut.** 1.58% and 0.66%.", "- **No image cut and no window cut.** 1.76% and 0.80%.")
r("- **Known planets.** The search recovers", """- **Known planets, counted: found 1 of 5, expected 3.5 +- 0.8.** Five stars of the sample have a published velocity planet of 0.3 to 13 Jupiter masses in our period range. Only GJ 317 b is found. In three stars a stronger signal of longer period hides the planet: GJ 3512, HD 113538 and TYC 2187-512-1. Such stars are the ones that no longer count. The fifth, HIP 79431 b, gives S = 15 where 80% of similar injected planets pass 22. So our rates hold for giants without another strong companion, and say nothing about the others. Two stars are too few to test the completeness itself.
- **Known planets, others.** The search also recovers""")
r("completeness", "completeness", t.count("completeness"))
r("GJ 3512, which has a published giant and a second planet, fails the one-orbit residual cut. The small-star rate is therefore conservative.", "GJ 3512, a small star with a published giant on 203 days, does not count: our search sees only the longer signal of its second companion.")
r("6. **Injections.** Five planets in each of 2450 quiet stars, searched with the same code.", "6. **Injections.** Five planets in each of 2450 quiet stars (no signal with a false-alarm probability below 1%), searched with the same code. A star enters the rates only if it is quiet in this sense or if the planet itself is its signal.")
open(N + 'content.md', 'w').write(t); j = json.load(open(N + 'node.json')); u = j['summary']
for a, b in (("at a rate of 1.5% (1.0 to 2.1), against 0.7% (0.5 to 1.0) for 0.2 to 0.66 solar masses.", "at a rate of 1.7% (1.1 to 2.3) per star without another signal, against 0.8% (0.6 to 1.2) for 0.2 to 0.66 solar masses."), ("0.35% (0.19 to 0.59) and 0.47% (0.32 to 0.65), ratio 0.76 (0.18 to 2.5).", "0.40% (0.22 to 0.66) and 0.55% (0.38 to 0.77), ratio 0.72 (0.17 to 2.4)."), ("is a 1.2 sigma hint", "is a 1.1 sigma hint")): assert u.count(a) == 1, a; u = u.replace(a, b)
j['summary'] = u + " Corrected on 29 December 2026: stars whose other signals hide a planet no longer count, which raises all rates by 11 to 24%."; open(N + 'node.json', 'w').write(json.dumps(j, indent=2, ensure_ascii=False) + '\n')
