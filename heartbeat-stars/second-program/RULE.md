# Acceptance rule (frozen before any run on the blind set as a whole)

**Data.** Up to 4 TESS sectors per star from MAST by position (TESS-SPOC, then SPOC, then QLP), different years preferred. Two versions: corrected flux ("c": PDCSAP, or SYS_RM for late QLP, or QLP simple flux when nothing else exists) and simple-aperture flux ("s").

**Model.** The pulse is the equilibrium-tide (Kumar et al. 1995) shape with e and w from the orbit, conjunctions at nu + w = 90 and 270 deg: dF = S (a/r)^3 (1 - 3 sin^2 i sin^2(nu + w)), S >= 0, 0 <= sin^2 i <= 1, plus a boosting term cos(nu + w) with a 400 ppm prior. The slow trend and the star's own variability are a Gaussian process fitted together with the pulse. Its settings are chosen per star with the pulse found at ANY phase taken out, so the given time is not favoured. Steady sinusoids faster than max(2.2 / pulse width, 1.5 per day) are removed first. Narrow repeating dips (eclipses) are found and masked.

**Statistic.** T = improvement in chi^2 by the pulse. T_pred: phase within tol = 3 sigma(time) + 0.2 pulse widths (at most 0.15 of the orbit), orientation within 20 deg of w (mod 180). T_any: any phase, any orientation. If the period error smears the phase, a few periods within 2.5 sigma are tried, in the null as well.

**Null.** The same T for the same star at 30-100 wrong periods (0.62 to 1.6 P) times all phases, after taking out the best pulse at P. n99 = 99% point for T_pred, any_max = largest T_any at a wrong period, p = share of null trials at or above T_pred.

**PULSE AT PREDICTED TIME**, all of:
1. T_pred >= max(1.3 n99, 12) and p <= 0.003 + 1/(number of null trials);
2. rho = T_pred / T_any >= 0.7 (boosting included in both): the given time and orientation are nearly as good as the best ones;
3. orientation from the light curve, free fit, within 30 deg + 2 sigma of w (mod 180);
4. the pulse shape holds >= 35% of all variation that repeats with P (free harmonic fit);
5. it repeats: at least 2 stretches of data, and at least 60% of those that should show it, do (>= 30% of the expected gain); no stretch holds 90% of the signal; at least 2 passages observed.

**PULSE AT OTHER PHASE**: T_any >= max(1.25 any_max, 18), rule 4 holds for it, best phase outside tol, and freeing the orientation at the given time does not reach rho 0.7.

**UNCLEAR**: a clear pulse near the given time whose orientation does not fit; a periodic signal of another shape (eclipses, spots); a marginal signal (p <= 0.03); fewer than two passages; or a pulse of 600 ppm peak to peak would have been missed.

**NO PULSE**: none of these, and a pulse of 600 ppm or smaller would have been seen (99% null level).

**Two fluxes.** Both are judged by the same rule. A pulse in either counts, unless the other one shows it at another phase (then UNCLEAR). Rule in code: rule.py; test in code: hb.py.

**Leak, stated.** A bug in my control-star selection (no distance in the catalogue reply) made three "control" stars the blind stars themselves: I saw program output for H001 (a strong signal at the given time), H002 and H014 (none) before freezing. No threshold was set from them: the thresholds come from the made-up pulses in inject.jsonl, all in other stars at least 0.15 deg away.
