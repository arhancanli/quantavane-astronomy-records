# How many close-in giant planets fall into their stars as strongly as WASP-12 b?

An update of Adams et al. 2024 (arXiv:2404.07339) with TESS transit times up to 2026.
Arhan Canli, Quantavane, Dubai. Version 2, 23 December 2026. Preprint, not peer reviewed.

**Changes against version 1:** version 1 gave remaining lifetimes that were too short by a factor of 1.5, because a formula for the size of the orbit was used with the period (2/13 instead of 3/13). Corrected are the column `life_at_wasp12_strength_myr`, `life_myr`, `life_breakup_myr`, `rate` and `rate_high` in `data/numbers.json`, and the sentences that use them. WASP-12 b has 0.72 million years left at its measured rate, not 0.48. The counts, strengths and predicted times are the same as before.

## In plain words
A star can pull a close planet inwards. The planet's year then gets shorter, and its transits come early.
We looked at 13 objects, 12 planets and one brown dwarf (KELT-1 b), whose transits are timed well enough to see a pull as strong as the one on WASP-12 b.

- Only WASP-12 b surely falls in that strongly: 1 of 13, about 8 per cent. With so few objects the true share could be anywhere from 0.2 to 36 per cent.
- WASP-4 b also passes the rule we had written down in advance (2 of 13, about 15 per cent, 1.9 to 45). We set it aside after we had seen the result, because velocities measured by other teams point to a distant companion that moves the star.
- Three of the 13 would be gone in less than 0.2 million years if they were pulled that strongly. Nobody would see them, so they say nothing. Without them it is 1 of 10.
- This counts only planets that are still there. It is not the share of planets that end in their stars.

That only WASP-12 b surely decays had been said before, by Adams et al. 2024 (1 of 43 planets), Alvarado et al. 2024, Winn & Stefansson 2025 and others. New here are the common scale, the interval, the newer TESS times, and the files.

## A test for anyone: WASP-4 b
`data/wasp4_predictions.csv` gives the time of one transit in each year from 2027 to 2031, as predicted by decay and by a companion. In 2026 the two agree within 3 seconds, so times cannot decide now. The difference is 19 seconds in 2027, 38 in 2028 and 147 in 2031, but the predictions have errors too. With one more TESS sector a year the wrong model should be 3 errors off in 2029 (companion right) or 2030 (decay right).

## The rule, fixed before the results were seen (23 December 2026)
1. Strength = measured change of the period, divided by the change expected if the star responded as WASP-12 does (tidal quality factor 175 000).
2. An object counts if the error of its strength, from the first program, is at most 1/3. The value itself plays no role.
3. "As strong as WASP-12 b" means a strength above 0.5. The share gets an exact binomial interval.
4. WASP-4 b: both models are taken from their papers and not fitted again. They are compared with new times only if they differ by three times the combined error. They do not in 2026, so no comparison was made.

Decided after the results were seen: WASP-4 b set aside; six times of WASP-43 b left out; whole papers drawn again for the errors; distances taken from the literature; the count without three objects.

## Files
| file | content |
|---|---|
| `paper.pdf`, `paper/` | the note and its source |
| `data/transit_times.csv` | all transit times used, with sources |
| `data/results.csv` | period change and strength for 13 + 3 objects |
| `data/planets.csv` | masses, distances and where they come from |
| `data/candidates.csv` | the 27 planets looked at, and why they are in or out |
| `data/sample_cuts.csv` | the count for other limits |
| `data/single_transits.csv` | 1752 single transits timed here (TESS, and CHEOPS for WASP-103 b) |
| `data/injection_test.csv` | blind test with shifted light curves |
| `data/traced_times.csv` | 40 random published times traced to their papers |
| `data/wasp4_predictions.csv`, `wasp4_difference.csv`, `wasp4_model_inputs.csv` | WASP-4 b |
| `data/literature_values.csv` | numbers in the note taken from other papers |
| `data/numbers.json`, `data/wasp4_numbers.json` | other numbers in the note |
| `data/start_values.csv` | start values for timing the light curves |
| `code/` | the programs |

## Columns
Times are mid-transit times in BJD (TDB). ms/yr = milliseconds per year. Errors are one sigma.

**transit_times.csv** `object`; `epoch` transit number; `bjd_tdb`; `error_s` error as published or measured; `error_used_s` the same, at least 5 s for published times, 2 s added in square to our own; `kind` published, TESS or CHEOPS; `source` who measured it; `collection` where we took it from (bibcode); `references` references as given by the collection, the last one measured the time; `scatter_group` 0 published and 1 measured here with the second program (each group has its own extra scatter); `used` 0 for six times of WASP-43 b that come early.

**results.csv** `in_sample` 1 for the 13; `n_times`, `n_sources`; `first_year`, `last_year`; `dpdt` change of the period in ms/yr; `dpdt_err` error used, the larger of `dpdt_err_formal` and `dpdt_err_resampled` (empty for KELT-1 b: too few times); `dpdt_first_program`, `..._err` from the first program; `dpdt_expected` change at strength 1; `strength`, `strength_err`; `sigma_below_full` and `sigma_below_half` distance from strength 1 and 0.5 in errors; `sigma_below_full_with_shape_error` with the error of the distance added; `chance_above_half` chance that the true strength is above 0.5 by the error alone; `..._own_shape` the same with the distance from our own fits; `life_at_wasp12_strength_myr` time until the orbit has shrunk to nothing at strength 1, in million years: 3/13 of the period divided by the size of `dpdt_expected`.

**planets.csv** `type`; `in_sample`; `period_d`; `mass_jup`; `star_mass_sun`; `mass_source`; `a_over_rstar` distance in units of the star's radius, with `..._err_plus`, `..._err_minus` (0 = not given), the paper and `read_in` where we read the value; `..._own_fit` distance, impact parameter and radius ratio from our light-curve fits; first program as above.

**candidates.csv** `error_expected_before` error of the strength expected from published errors; `error_first_program` error reached; `outcome`.

**sample_cuts.csv** `shape` which distances; `largest_strength_error` the limit; `n_objects`; `strong_and_sure` strength above 0.5 and more than three errors from zero; share for 1 of n with its 95 per cent interval; `objects`.

**single_transits.csv** `sector_or_visit`; `epoch`; `bjd_tdb`; `error_s`; `relative_depth` depth divided by the mean depth.

**injection_test.csv** `injected_ms_per_yr`, `injected_strength` what was put in; `found_strength`, `error`; `verdict`; `correct`. Strengths here use the distances of our own fits.

**traced_times.csv** `found_in` the paper in which the time stands; `outcome`.

**wasp4_predictions.csv** `epoch` counted from the reference transit of Basturk et al. 2025; `utc_at_la_silla`, `altitude_deg` for an observer there; `bjd_tdb_decay`, `error_decay_s` (`_uncorrelated_`: if the printed errors are independent); `bjd_tdb_companion`, `error_companion_s`; `companion_minus_decay_s`; `difference_over_error`; `bjd_tdb_circular_orbit`, `circular_minus_decay_s` for the circular orbit of Harre et al. 2026, added after the rule was fixed.

**wasp4_difference.csv** the same differences every quarter of a year. **wasp4_model_inputs.csv** times that fix the error matrices, and the middles of the TESS sectors.

## Run it again
Python 3 with numpy, scipy, astropy and matplotlib, in the folder `code`:

    python3 fit_periods.py                      period changes, strengths, shares (about ten minutes)
    python3 wasp4_predict.py                    WASP-4 b
    python3 make_figures.py ../paper            figures and tables
    python3 check_paper.py ../paper/paper.tex   checks every number in the text against the files
    python3 time_transits.py get "KELT-1 b" FOLDER     and     time "KELT-1 b" FOLDER

## Please cite the people who measured
Most of these times were measured by others. If you use them, cite the papers in `source` and `references`, and the collections: Ivshina & Winn 2022 (ApJS 259, 62), Harre et al. 2023 (A&A 669, A124), Harre et al. 2024 (A&A 692, A254), Maciejewski et al. 2024 (A&A 692, A35). The CHEOPS light curves are those of Barros et al. 2022 (A&A 657, A52). TESS: doi:10.17909/t9-nmc8-f686.

Text, tables and code of this deposit: CC BY 4.0. The work was done with the help of an AI system, as stated in the paper.
