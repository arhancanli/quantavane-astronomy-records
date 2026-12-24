# RULE: does the echo claimed in GW190521 show in the heavy mergers seen since? (written 24 Dec 2026 before any stretch of data after these mergers was filtered for this question; hash in data/rule_frozen.txt)
## Known before (not blind in these points)
The claim and all later looks in MAP.md. Two of the 15 events (GW251013_024414, GW251031_185915) were among the 42 of our paper and were opened there with another template (one echo, barrier). The LVK's p-values for GW231123, GW231028, GW231001 (other methods, nothing seen). Adamenko's p-values for GW231028, GW231123, GW250912 (0.31, 0.84, 0.81; about a fifth of the sensitivity).
## Events: chosen by mass, not by echo
All mergers seen after the claim's data (since May 2023) in GWTC-4.0 to 6.0 with a listed source mass of the remnant of 100 suns or more and at most one false alarm in 100 years, with Livingston data: GW231123_135430, GW231028_153006, GW230922_040658, GW230601_224134, GW231001_140220, GW251031_185915, GW251013_024414, GW250912_064008 (L1, V1), GW230814_061920, GW231005_021030, GW241125_010116, GW251021_032215, GW250629_121304, GW250629_055036, GW231029_111508 (L1 only). None is dropped after opening. H1 and L1, Virgo only for GW190521 (as in the claim) and GW250912.
## Program 1: the claim's own model
h = h_GR [1 + A e^{i phi} (R + R^2)], R = + exp(-|w - 2 Omega_H| / 2 T_H) e^{-i w dt}, dt = 4 M (1 + 1/sqrt(1-a^2)) ln(M Lambda / M_Planck) (their equation, without our factor 1.8); phi flat, log10 Lambda flat between -13 and 13, A flat between 0 and 2, two echoes. h_GR: IMRPhenomXPHM with all parameters from the public posterior samples of the event (relativity fit); Bayes factor = average over these samples of the likelihood ratio with against without echo. 20 to 900 Hz. Noise spectrum from the surrounding 512 s.
## Program 2: the template of our paper
code/map/echo_map.py unchanged: one echo, exact barrier, phase factor (both signs), IMRPhenomXAS fitted to the merger, distance free over the same 26 powers of ten in each event.
## Controls, before the verdict counts
C1 **GW190521 with the claim's settings must give the claim back.** Their table III for IMRPhenomXPHM, Planck length held, two echoes: factor 4. Pass: ours between 2 and 8. With the distance free (theirs 7.5, +3.8 -2.3, NRSur7dq4): ours between 2.5 and 15, median A between 0.45 and 1.64, first echo within 0.15 s of 1.272 s. If C1 fails, no verdict on the claim is given, only our own limits.
C2 Echoes of the claim's kind planted in the noise around the heavy events (sizes 0.3, 0.45, 0.6, 0.8, 1.07; phase, distance and samples drawn): the stack finds 0.8 with a median best size between 0.65 and 0.95; the 90 and 95 per cent CLs limits cover at least 88 and 93 per cent.
C3 The merger model fits: matched loudness of the samples at least 0.85 of the listed one in the median event, and no event below 0.6 (else named).
C4 Winner's bias: GW190521-like echoes of known size in the noise around GW190521; among those that reach a factor of 7.5 or more, how large is the fitted size against the true one? Reported beside the verdict.
Noise rule: stretches of noise in which the first-echo filter peaks at 6 or more are not used; an event window that breaks it is looked at by hand first.
## Statistic and verdict (program 1, sign +, all 15 later events, one common A)
T = sum of the logarithms of the likelihood ratios at A = 0.8. Chance of noise from 4000 artificial catalogues of real noise. Limits by CLs.
- **HOLDS**: chance of noise below 0.001 AND the best common A lies between 0.45 and 1.64 (90 per cent range of the claim).
- **FALLS**: the 95 per cent CLs limit on a common A is below 0.45, the lower end of the claim.
- **FALLS AS FITTED**: that limit is below 1.07 but not below 0.45.
- **CANNOT TELL**: everything else.
A verdict speaks only about an echo of the SAME relative size in heavy mergers. It never says that GW190521 has none.
Side numbers, no choice among them: sign -; the two nearest and loudest (GW231123, GW231028) alone; without them; Planck length held; program 2 (both signs); each event alone (15 chances: "seen" in one event needs p below 0.0005).
Program 2 agrees if its verdict is the same or next to it, and its limit is within a factor of 1.5 after the difference of the templates (loudness of one against two echoes) is taken out.
