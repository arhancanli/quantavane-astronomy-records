# RULE_MAP: limit on a warm surface at ANY distance from the horizon (written 24 Dec 2026 before my own map was computed; hash in map/rule_frozen.txt)
## What had been seen before (this is NOT a blind measurement)
1. My own opening of the same 42 stretches of data at one depth, the Planck length (RULE.md: plain limit 0.030, CLs 0.089 for sign +, 0.133 for sign -). 2. The referee's exploratory map (check2/fig_map.png, other recipe: flat prior in the complex plane; sign + only): below 0.16 everywhere between 1e-46 and 1e-21 m, a bump near 1e-31 m with a chance of 0.11. 3. The referee's limits with the echo time free by 15 per cent (0.133). Nothing below was chosen to move these numbers; choices are taken over from RULE.md or are forced by the question.
## Quantity
The same template as RULE.md: merger wave x |reflection of the Kerr barrier| x exp(-|w - m Omega_H| / 2 T_H) x phase, first echo only, A = 1 = the whole observed wave started inside the barrier. New: the surface sits at a proper distance d = 10^k Planck lengths from the horizon, the SAME d in all events. Echo time dt = 4 M (1 + 1/sqrt(1-a^2)) [ln(1.8 M / m_Planck) - k ln 10] (the constant 1.8 is good to about 1 per cent of the time, that is 0.4 in k).
## Grid
k = -13 to +35 in steps of 0.5. MAIN range -13 to +13 (the 26 powers of ten left free in arXiv:2301.00025). WIDE range above +13 up to +35 (about 1.6 m), echo times down to about 100 M: reported only where the marks hold there.
## Events, masses, spins
The 42 events of RULE.md. Masses, final (redshifted) mass M and final spin a of ALL events from the LVK posterior samples (Zenodo 24406113, 20348005, 20348006, 17014085, 8177023, 6513631; about 2100 samples each, map/post). This repairs GW241127 (0.46 from the effective spin; the posterior says about 0.565). Medians for the template, the joint samples for the echo time and for the injections. An event whose file can not be read keeps the table values and is named.
## Prior of the echo time at each depth
The posterior samples of (M, a) pushed through the formula, smoothed by 1 ms. No term for the depth: the depth is what is scanned.
## Statistic and limit
Per event the likelihood ratio averaged over the phase and over the echo time; T(k) = sum over events of its logarithm at the reference amplitude 0.1 (outside template 1.2, flat reflectivity 0.05). 90 per cent limit by **CLs from the start**: chance of a T as low as the observed one with an echo of size A, divided by the same chance without echo, = 0.1. The plain recipe frozen in RULE.md is dropped, because it gave 0.030 where noise alone gives 0.091: it turns a low noise fluctuation into a strong limit that the data can not carry. CLs is always weaker. Background: 600 fake mergers per event in the real noise around it, 4000 artificial catalogues; the same noise rows at all depths and for both signs.
Both signs of the phase, always both reported; the headline is the weaker one.
Side tables on the same grid: outside template, flat reflectivity.
## Injections
At EVERY depth of the grid: ten sizes, random phase, mass and spin drawn from 16 joint posterior samples per event. In raw strain: simulated mergers with an echo of 0.3 at k = -13, 0, 13, 25, 35.
## Marks before the event windows are read
N1 the filtered noise has scatter 1.00 +- 0.05 (sum of events; single events may be off up to 0.1). N2 relativity-only mergers, 8 for each of the 8 loudest events, go through the whole map: flat p-values in five bands of depth (-13 to -5, -4.5 to 4.5, 5 to 13, 13.5 to 24, 24.5 to 35) for both signs: KS p > 0.005 each; a band that fails is reported as not valid. N3 the CLs limit covers at least 88 per cent of injected echoes of 0.1 and 0.2 at k = -13, 0, 13, 25, 35. N4 echoes put into raw strain come back: median best size / true size between 0.85 and 1.15 at each of the five depths.
Noise rule as in RULE.md (windows with a plain-merger peak of 6 or more are bursts, the event window included).
## Something seen?
The price of the scan is paid with the artificial catalogues: smallest local chance over all depths of the main range and both signs, compared with the same number in catalogues without echo. "Seen" needs a global chance below 0.001; then each detector alone, the noise of that minute, known lines. Between 0.001 and 0.05: a fluctuation, named with its global chance.
## Record against 0.4 (arXiv:2301.00025, 47 events)
There the depth is free in EACH event over the 26 powers of ten, phase free, two echoes, no barrier factor. So the partner number is a stack with the depth free in each event, uniform in k from -13 to +13 (named 'free'). RECORD if (a) 'free' is below 0.4 for BOTH signs, observed and expected, and (b) the map stays below 0.4 at every depth of the main range for both signs.
## Like for like against 0.183 and 0.187 (Zenodo 25396992)
Echo time flat between -15 and +17 per cent around the Planck-length value, plain recipe beside CLs. This comparison, not the bare Planck-length number, goes beside 0.183.
## If only the later part of the wave starts inside
Same limit at k = 0 for an echo made only from the wave after the peak, and after peak + 10 M.
## Second program
code/map/echo_map2.py (other waveform, other noise estimate, cut instead of subtraction, phase free in each detector), 10 loudest events, k = -10, 0, 10, 20, 30, both signs, its own CLs. Agreement: expected limits within 25 per cent of program 1 on the same events, observed limits within a factor 1.5.
