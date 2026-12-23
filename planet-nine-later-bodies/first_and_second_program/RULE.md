# RULE, planetnine lane (written 23 Dec 2026 23:58 +0400, before any test was run on the new objects)
QUESTION. Do the distant bodies that are NEW to the 2021 claim (Brown and Batygin 2021, arXiv 2108.09868, "BB21") have long axes and orbital poles on the side published then, more than the circumstances of their discovery alone would give?
HONEST START. Not blind in the strict sense: elements are public. Before writing this I had read in papers (Siraj, Chyba and Tremaine 2410.18170 and 2604.25990) the perihelion longitudes of 2016 SD106, 2018 VM35, 2021 DK18, 2014 WB556 and the statement that 2017 OF201 and 2023 KQ14 weaken the clustering. Not seen: 2021 RR205, 2024 FX28, 2025 LS2 and all objects of 2026. The protection is that the cuts are the published ones and everything below is mechanical.
WORDS. varpi = longitude of perihelion. The bodies' published side is varpi about 60 deg (between 7 and 118); the planet itself would lie opposite (about 250).
## Orbits
JPL small-body query of 23 Dec 2026 (data/sbdb_tno_20261223.json), turned into barycentric elements (Sun plus planets). Discovery place: the object at the middle of the half month coded in its designation.
## Samples (fixed)
OLD = the 11 objects of BB21 Table 1.
NEW (main) = every object with barycentric 150 < a < 1000 au, q > 42 au (BB21's cut, 'recommended for any analyses going forward including newly discovered objects'), at least two oppositions (arc > 200 d), not in Table 1 and not published before 20 Aug 2021. That is 8: 2016 SD106, 2017 OF201, 2018 VM35, 2021 DK18, 2021 RR205, 2023 KQ14, 2024 FX28, 2025 LS2. Left out: 2014 WB556 (published in 2020, silently absent from BB21; variation), 2015 TG387 and 2019 EU5 (a > 1000, BB21's cut).
WIDER = BB19's cut (a > 230, q > 30, arc > 200 d) without BB19's 14 objects; frozen direction from those 14.
SHORT ARCS = objects of 2026 with one opposition that pass the main cut on paper: shown apart, no weight (Hemmann 2608.04287: two of three such orbits collapsed).
## The published claim as a frozen hypothesis H1
Density of angles exp(k cos(varpi - m)) * exp(kp (sin i / sin 16 deg) cos(Omega - m_p)); H0 is k = kp = 0. Flat priors on m, m_p, on k and kp in 0 to 4. The posterior from OLD alone, with the bias model of statistic 2, IS H1. Nothing of it is refitted with new objects.
## Statistic 1 (needs no survey map)
At discovery an object with given a, e, i, sky place and distance could have had exactly four orientations (rising or falling in latitude, before or after perihelion), equally likely for any survey if angles are random. BF1 = probability of the real choices under H1 / under H0 (each 1/4), averaged over the posterior. p1 = exact or sampled chance under H0 of a BF1 at least as large (and as small).
## Statistic 2 (discovery circumstances, the method of Brown 2017, BB19, BB21)
Every known discovery of a body beyond 30 au is a place on the sky where a body as bright or brighter could have been found. For each new object all orientations that put it there bright enough are collected (H + 5 log r Delta not fainter than the real find; weight r^2 for time spent; inclination held; two latitude branches). BF2 = product of H1 density over its mean on this cloud. Also p2 = chance that random objects from the clouds (inclinations sin i exp(-i^2/2/16^2) as BB21) have a mean (x,y,p,q) as far along the OLD direction (mean of OLD minus its bias mean) as the real ones.
Variations, reported all: V1 weight flat in true anomaly; V2 finds divided by the density of bodies at their latitude; V3 only finds beyond 50 au; V4 only finds within 1.5 years of the object's own; V5 with 2014 WB556; V6 only the 4 designated after 20 Aug 2021; V7 only a < 600 au; V8 perihelion alone, V9 pole alone; V10 leaving out each object in turn.
## Controls that must come out right
K1 BB21's chance for OLD (0.4 percent) from my bias model with finds before 20 Aug 2021: between 0.1 and 1.6 percent.
K2 BB19's mean of its 14 objects, (x,y) = (0.13, 0.43) and (p,q) = (-0.02, 0.13), each within 0.03.
K3 Siraj 2026, two-dimensional conditional method on BB21's 11: 2.2 sigma at 41 deg; mine within 0.3 sigma and 20 deg.
K4 artificial new samples without a planet: BF1 and BF2 average to 1 (a property of a true Bayes factor), chance values uniform (5 percent level hit 3.5 to 6.5 percent).
If K1, K2, K3 or K4 fails, the matching statistic is not used for a verdict and that is written.
## Power
The same 8 bodies drawn 2,000 times with H1 true (parameters from the posterior) and with H0 true. Reported: how often each BF passes 10 or falls below 1/10. Then N bodies like these (8, 16, 32, 64, 128): the N at which 90 percent of both kinds of worlds reach 100 or 1/100.
## Verdict (both statistics together)
Supports: BF1 and BF2 > 10. Against: both < 1/10. Leans: both on the same side of 1 and their geometric mean beyond 3 (or 1/3). Otherwise undecided. The number published is BF2 with BF1 beside it.
