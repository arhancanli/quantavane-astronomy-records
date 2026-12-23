# What the columns mean

All ln B values are natural logarithms of the ratio of the evidences with and without the molecule. "Smaller of two" means the smaller value of the two reductions JExoRES and JexoPipe of the same visit.

**tables/spectra.csv**: `planet`; `reduction` (JExoRES, JexoPipe; "one" where only one was used); `wavelength_um` centre of the channel in micrometres; `half_width_um` half its width; `depth_ppm` transit depth in millionths; `error_ppm` quoted error; `used` 1 if the channel lies in the range used for the count.

**tables/real_lnB.csv**: ln B of every molecule for the real spectra. `program` A or B; `planet`; `molecule`; `lnB_JExoRES`; `lnB_JexoPipe` (the same value twice for planets with one reduction).

**tables/fakes_program_A.csv.gz**: one line for each artificial spectrum. `planet`; `case` (quoted; flat_truth: no features at all in the true spectrum; scaled_to_fit: errors enlarged until the basic model fits; corr0.15, corr0.30, corr0.45: neighbouring channels correlated; x1.2, x1.3: errors 20 and 30 per cent larger); `fake` its number; `best_lnB` highest over all molecules of the smaller of two; `number_ge2` how many molecules have at least 2 in both; `DMS_lnB` smaller of two for DMS; `best_JExoRES_alone`, `best_JexoPipe_alone` highest over all molecules in one reduction.

**tables/fakes_program_B.csv.gz**: the same for program B. `baseline` gas (basic model with the undisputed gases), flat (a level only), slope (a level and a slope); `case` also "real" (the real spectrum) and "team" (scatter between teams added on top of the quoted errors), "team+corr" (the same with correlated scatter); `best16_lnB` highest over the gases of the 2025 paper that can be tested; `best_chi2_gain` the best gain in chi2 instead of ln B.

**tables/k218b_all_molecules_A.csv.gz, _B**: K2-18 b, noise as quoted: one line for each molecule, `real` value and one column for each artificial spectrum, always the smaller of two.

**tables/dms_alone.csv**: DMS alone in K2-18 b. `program` (B flat, B slope: other baselines; chi2 gain: another measure of fit); `case`; `real_value`; `hits` artificial spectra that do at least as well; `fakes` how many were made. Chance = (hits+1)/(fakes+1).

**tables/library_size.csv**: `molecules` DMS and this many minus one others, chosen at random; `chance` that any of them does as well in noise as DMS did.

**tables/visits.csv**: `program`; `temperature_K` of the atmosphere; `visits`; `chance_lnB_ge2_in_both` that a real DMS signal reaches ln B of 2 in both reductions.

**tables/reductions_K2-18b.csv**: reductions of the discovery team against those of Luque et al. 2025, after they were brought to the same channels. `difference_variance_over_quoted` half the variance of the difference in units of the quoted variance; `lag1` correlation of neighbouring channels of the difference, `lag1_expected_white` what white noise gives after the change of channels; `other_error_over_quoted`; `other_error_plus_scatter_over_quoted`.

**tables/prediction_three_gases_A.csv.gz**: artificial second visits to TOI-270 d. `truth` noise (undisputed gases only) or real (one of the three named gases is there); `error_scale` factor on the quoted errors; `best3_lnB_both` the number S of the paper; `best3_lnB_JExoRES_alone` the same with one reduction.

**tables/prediction_full_search.csv.gz**: the same with all molecules. `correlation_with_first_visit`; `best3_lnB` (S); `best_of_all_lnB`; `number_ge2`; `best_of_all_two_visits_averaged` best molecule when both visits are averaged.
