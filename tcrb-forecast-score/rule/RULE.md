# RULE, tcrb lane (topic 60), written 24 Dec 2026 03:30 +0400, before any score was computed
QUESTION. How good have printed forecasts of recurrent nova eruptions been, those for T Coronae Borealis (T CrB) first, and what chance per half year is left for T CrB when only the eruption record is used?
HONEST START. Not blind: eruption dates are public, and before writing this I had read that T CrB had not erupted, that U Sco erupted in 2010.1 and 2022.4 (forecasts 2009.3 +- 1.0 and 2020.0 +- 0.7), T Pyx in 2011.3 (forecast 2052 +- 3), M31N 2017-01e on 6 Aug 2024 (forecast 1 Oct 2024 +- 3 weeks). No score, fraction or chance had been computed. The protection is that every forecast found is listed, with its place in print, and everything below is mechanical.
NEUTRAL WORDING. A forecast that did not come true is a result, not a mistake.
## Status date
TODAY = 24 Dec 2026 = 2026.98. T CrB counts as not erupted if at least three independent sources of December 2026 say so.
## What is a forecast
A number (centre with error, window, or list of dates) printed for the NEXT eruption of a named recurrent nova before the eruption. Tier P = journal, arXiv, conference abstract, ATel. Tier Z = deposits and web pages without any referee or known author; listed apart, never in the main numbers. Each forecast gets an issue date. Later quotations count as source only if they give the number.
Sorts: E = centre with error; W = window; C = centre without error; L = list of dates.
CLUSTER = one eruption of one star. Forecasts of the same cluster share one outcome and are not independent: in every fraction each cluster has weight 1, shared equally by its forecasts.
## Score 1, the error in units of the printed error (sort E only)
z = (eruption - centre)/error; for a star still silent, z is at least (TODAY - centre)/error (lower limit, used when positive; if not positive the forecast is open).
FAILED: |z| > 2 (or lower limit above 2). MISSED ONE SIGMA: |z| > 1. Windows: failed when the eruption lies outside or TODAY is past the end. Lists: failed date by date; the list as a whole fails only when the star erupts off the list by more than the printed error.
MAIN NUMBER K = the factor by which printed errors must be multiplied so that 68.3 percent of the weight has |z| inside. Lower limits enter with their value, so K is then itself a lower limit if it falls on one. Error by bootstrap over clusters (10,000).
Honest forecasts give K = 1. Pass mark for the sentence "printed errors of nova forecasts are too small": the lower end of the 95 percent range of K above 1. If not: UNDECIDED.
## Score 2, logarithmic, against the baseline (sorts E and W)
bits = log2 of (forecast density at the eruption / baseline density there), or for a silent star log2 of (chance the forecast gave to silence until TODAY / same for the baseline). Both distributions are cut at the issue date and use only eruptions known at the issue date.
Two readings: LITERAL (normal curve with printed error; windows have no literal score) and FORGIVING (95 percent of the forecast plus 5 percent of the baseline, the worst possible loss is then 4.3 bits). The forgiving reading is the main one. Sum over clusters of the mean per cluster.
## Baseline (no physics, only intervals)
ln of the intervals of one star scatter normally about that star's own mean with its own scatter s; 1/s^2 follows a gamma law over stars (nu0, s0), both unknown (flat in the logarithm, nu0 1 to 60, s0 0.02 to 1.5), learnt from the OTHER stars. The prediction for the next interval integrates over the mean (flat), s, nu0 and s0.
Stars and intervals: Schaefer 2010 (0912.4426) Tables 2 and 21 plus eruptions since; only intervals without a missed eruption by that paper's own table (T Pyx, RS Oph, U Sco single intervals, V745 Sco with 1963, V3890 Sgr), plus the fast ones outside the Galaxy with at least two clean intervals (M31N 2008-12a, M31N 2017-01e, LMC 1968-12a).
Variations, all reported: V1 Galactic stars only; V2 U Sco, CI Aql long intervals taken undivided; V3 equal scatter for all stars.
CHECK of the baseline: each clean interval after the first is predicted from the earlier ones of the same star and the other stars; the fractions reached must be flat (KS p above 0.05) and the middle 68 percent must hold 50 to 85 percent. If it fails, widen by the factor found and say so.
## T CrB chance table
Three records: A certain eruptions only (1866, 1946: one interval of 79.7 years); B plus December 1787; C plus October 1217 (seven cycles before 1787, one mean interval with scatter s/sqrt 7). Prior weights 1/2, 1/4, 1/4 (Schaefer's identification taken as an even bet), updated with the silence so far. Printed: chance per half year 2027 to 2031 for A, B, C and the mixture. The mixture is the main one; A and C are the honest range.
Precursors (high state, dip) are NOT used in it.
## Orbit test
Phases of 1866 and 1946 (JD of maximum, Table 2) with P = 227.5687 d. Statistic: distance d of the two phases; chance 2d. Trials: long-period recurrent novae with a known orbit where the same would have been noticed (4) times full or half orbit (2) = 8; both numbers are printed. Repeat with the period error and with the period change of 1946 claimed in print. With 1217 and 1787: shortest arc holding all four, chance by simulation. Control: the eight or nine eruptions of RS Oph on its own orbit (Rayleigh test).
Pass mark for "eruptions prefer an orbital phase": below 1 percent AFTER trials. Between 1 and 10 percent: UNDECIDED.
## Controls of the program
(a) invented forecasters with honest errors on the same clusters, with the same lower limits, must give K near 1 (middle 95 percent of the runs holds 1); (b) invented forecasters with errors 3 times too small must give K near 3; (c) the published chance of Pei et al. 2607.15245 (30.2 percent for the rest of 2026, 56.9 percent for twelve months from 11 July 2026) must come out of our code with their inputs.
## Second program
Written separately, other method (sampling instead of integration), agreement stated; difference above 10 percent of a main number must be explained.
## What the next eruption will decide (written before it)
For every open forecast: the dates that would make it right, and the chance of that by luck under the baseline.
