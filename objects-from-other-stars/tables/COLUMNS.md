# Columns
Densities are inert objects per cubic au with absolute magnitude below 22 in the r band. "Since 1I" means 19 October 2017 to 24 December 2026.
## main.csv (one line per slope, density 0.1)
q: slope of the size law, dN/dD = D^-q. expected, low, high: finds since 1I and 68 per cent range. none: chance of no inert find. expected_active_above_2km, none_active_above_2km: the same if all objects larger than about 2 km (H < 17) are active; _08km: larger than about 0.8 km (H < 19). two_or_fewer: chance of two or fewer finds of any kind. limit95: 95 per cent upper limit on the density. rubin_limit: Rubin's inert finds in ten years at that limit. rubin_printed, rubin_printed_024: as printed by Dorsey et al. (2025) for densities 0.1 and 0.24. route1, route2: expected finds from asteroid finds alone and from pointings alone. atlas_alone, catalina_alone: first finds by that survey (constants set by its finds with H < 22).
## versions.csv
group: single = main version and seven with one change or from an earlier stage of the work; two = two unfavourable changes together; other = other ways to the reach. expected_, none_inert_, two_or_fewer_: for the five slopes. slope_limit_...: the slope below which the chance is under 0.05. rubin_limit_: Rubin's inert finds in ten years at the 95 per cent limit on the density.
## reach.csv (cubic au since 1I, for objects of exactly this magnitude H in the V band)
reach_main: adopted. reach_fast_asteroids: route 1 after correction. reach_pointings: route 2. reach_lower_variant: Amendment 3. reach_first_frozen: rule as first written. closure_fitted_over_true: what route 1 returns for a simulated survey, divided by the truth. closure_applied: 1 if route 1 was divided by it.
## reach_by_size_other_routes.csv (cubic au since 1I)
last_seen_fast_finds, last_seen_all_finds: from the dates of the last observations of numbered asteroids, tied to the new fast ones or to all new ones. pointings_constant_0.7: ATLAS and Catalina alone, no multiplier.
## rubin_without_size_law.csv
Rubin's inert finds in ten years at the 95 per cent limit if all objects had this one magnitude H, for three reaches.
## asteroids.csv (near-Earth asteroids by magnitude H)
real_2023, from_pointings_2023: finds of all surveys, real and calculated by route 2. real_a_year_2025_26, of_these_fast_U_above_0.6: real finds a year, all and fast ones. U: speed of encounter with the Earth in units of the Earth's own speed. share_fast_real, share_fast_simulated. ratio_...: calculated over real finds, with chances fitted on H 22 to 28 or 20 to 23, before the repair, for all asteroids, for fast ones.
## surveys_2023.csv
constant: calibration constant of the survey, set by all its finds or by those with H < 22. It contains above all that others were first; it is not the efficiency of a telescope. 30 is the largest value allowed. calculated_, real_: first finds in 2023. interstellar_since_1I_q...: inert objects from other stars the survey should have found first since 1I, at density 0.1.
## facts.json
Single numbers quoted in the text.
