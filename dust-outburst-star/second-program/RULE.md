# Acceptance rule for "changed" (frozen 23 Dec 2026 14:32 +0400, before any measurement)

All twelve stars S01-S12 are treated alike. Nothing about them was looked up.

## What is measured
- WISE/NEOWISE single exposures (W1 3.4 um, W2 4.6 um), grouped by visit (one visit = one half-year stack; frames within 40 days).
  Method: direct fit to the pixels of all single exposures of one visit at once (no resampling). Beam = empirical beam built
  from bright, isolated Gaia stars of the same field. All Gaia sources within the patch sit at fixed Gaia positions (proper motion applied).
  Neighbours have ONE flux for all visits; the target star has a free flux per visit; sky is free per visit.
  Second version (check): neighbours within 15 arcsec free per visit as well.
- Errors: the same code is run on at least 40 comparison Gaia stars of the same field, chosen by brightness only. The error of a half-year point is the larger
  of the formal error and the robust scatter (1.48 MAD) of comparison stars at that flux level.
- 2010-11 against 2014-24: zero point tied to the comparison stars, visit by visit.

## Infrared "changed" = ALL of
1. In at least one band: |mean(last four visits) - mean(2010-11 visits)| > 5 sigma, OR at least two visits of the same sign lie more than 5 sigma from the median of the series.
2. Amplitude above 10 per cent of the star's median flux (keeps out beam and calibration effects).
3. Its largest deviation in sigma is larger than that of at least 95 per cent of the comparison stars (a variable comparison star is allowed, but counted and reported).
4. The changed light in the before/after difference picture sits on the star: offset below 3 sigma of its position error or below 0.5 arcsec, and no other Gaia star is closer to it.
If 1-3 hold and 4 fails: "neighbour changed", not the star. If the two bands disagree in sign, it is reported as such.
Between 3 and 5 sigma: "hint", not "changed".

## Visible "changed" (Gaia DR4 epoch photometry, G first) = ANY of
a. slow: half-year medians differ by more than 5 sigma AND more than 2 per cent (0.02 mag);
b. dips: at least 3 transits on at least 2 different days, each fainter than the median by more than 5 robust sigma AND by more than 5 per cent;
c. scatter: robust scatter in G more than 3 times the expected value for that magnitude (expected value: median of the other stars and of the comparison stars at similar magnitude).
Rejected transits (Gaia's own flags) are not used. A signal present in G but not in BP nor RP where they are precise enough to show it is a "hint" only.

## SPHEREx (2025 to now, 3.0-5.0 um)
One value per half-year in two windows, 3.0-3.8 um and 4.0-5.0 um, calibrated on at least ten constant neighbours.
"Falling" or "rising" needs > 5 sigma between half-years; 3-5 sigma = hint; below that "steady within the error". Errors come from the scatter of the constant neighbours at the same flux level, treated in exactly the same way, and so contain the blending.
A step between WISE 2024 and SPHEREx 2025 is only claimed if it exceeds 5 times the scatter that constant neighbours show between the two instruments.
