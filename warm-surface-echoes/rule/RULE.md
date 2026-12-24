# RULE: echoes after black hole mergers (written 24 Dec 2026 before any strain later than 0.12 s after a merger was filtered; hash in data/rule_frozen.txt)
## Question
If the surface of the remnant reflects like a warm quantum surface ("thermal" or Boltzmann reflectivity, exp(-|w - m Omega_H| / 2 T_H)), how loud can the first echo be? A = 1 is the full prediction when the wave starts inside the barrier (interior template, Wang, Oshita, Afshordi 2020, eqs. 17, 20, 21). In print: A < 0.183 at 90 per cent (66 events, Zenodo 25396992 v1.8), A < 0.4 (47 events, 2301.00025).
Second scale: E = 1 is the full prediction when the wave comes from outside the barrier (exterior template). In print: E < 1.86.
## Events
Every event in data/ev.json (34 of the ringdown lane, chosen there by loudness, plus 8 loud ones missing there, chosen by the PREDICTED echo loudness in the older public search) whose merger is recovered with loudness >= 8 in the detectors on disk. GW200129 and GW191109 are left out (known noise bursts at the merger). GW250207 and GW230814: Livingston only.
## Template
Merger wave (IMRPhenomXAS at catalogue median masses and spins, scaled and turned to the best fit of the merger itself, data up to +0.12 s) times the exact Kerr barrier (own Teukolsky integration, code/kerr_gamma.py; reflection is 1 at w = m Omega_H to 7 digits) times the surface. First echo only. Phase free (one per event, common to both detectors). Delay = 4 M (1 + 1/sqrt(1 - a^2)) ln(1.8 M / m_Planck), prior Gaussian with the width from the catalogue errors of mass and spin plus 1 per cent for the depth of the surface, cut at 2 sigma.
## Statistic
Per event: likelihood ratio averaged over phase and delay; T = sum of its logarithm at a fixed reference amplitude (0.1 interior, 1.2 exterior, 0.05 flat reflectivity, 0.02 train of 2016). Limit: the amplitude whose injections (random phase, 16 draws of mass, spin and depth per event) into real noise around the same events exceed the observed T in 90 per cent of 1500 trials. Beside it the Bayesian 90 per cent limit for a flat prior.
## Noise rule (added 24 Dec 10:2x after looking at background scatter only, before opening)
Background windows in which the plain merger filter peaks at 6 or more are noise bursts and are not used. Events with more than 20 per cent of such windows are left out. If an EVENT window breaks the same limit it is looked at by hand before anything is combined (a plain copy that loud is excluded in print already).
## Main number and side numbers
MAIN: interior template, sign +, all events. SIDE (no choice among them): sign -; exterior; flat reflectivity R at the Planck depth and with one common free depth (print: R < 0.059 at 90 per cent, GW250114 alone, 2610.12429); the template of Abedi et al. 2016 (10 echoes, decay 0.9, sign flipping, spacing and first delay scanned); a search free of a template (H1 x L1 power in 20 ms, 30-450 Hz, 0.05 s after the merger to 1.25 delays).
## Marks before opening
M1 the filtered noise has scatter 1.00 +- 0.05 for the main template. M2 simulated relativity-only mergers in real noise (10 each like GW250114, GW240920, GW231226, GW240621, masses off by 1 per cent, spin by 0.05) give flat p-values (KS p > 0.01) in every search. M3 an injected echo comes back: coverage of the limit 86-94 per cent at A = 0.1 and 0.2.
## Trials
Five template searches and one free search: "seen" needs p < 0.001 in the main search, or p < 0.0002 in any other; then each detector alone, the noise at that minute and known lines come first. Anything between p = 0.001 and 0.05 is reported as a fluctuation.
## The claim of 2016
Its best fit A = 0.1 with decay 0.9 is excluded if p of the observed T under injections of A = 0.1 is below 0.001, (a) on GW150914 alone, (b) on all events after 2017.
## Record rule
RECORD only if the main limit is below 0.183 AND the EXPECTED limit written down before opening is below 0.157 (the expected limit of the older search), so that luck alone cannot make it.
## State of the marks when the rule was frozen
M1 passed (scatter 0.99 to 1.01 in all 42 events after the noise rule). M2 passed (40 simulated relativity mergers; KS p 0.11 to 0.97 in six searches). M3 passed (logs/cover.log).
EXPECTED limits without an echo, written before opening (logs/tests.log): interior + 0.091 (68 per cent of the cases 0.043 to 0.135), interior - 0.090, exterior 1.24 (0.55 to 1.64), flat reflectivity at the Planck depth 0.050 (0.020 to 0.071). The first forecast from catalogue loudness alone was 0.094 for the main number. So the main number can be a record without luck; exterior and flat reflectivity can not be called records unless they fall below the printed values, and then only "by luck of the noise within the expected range".
