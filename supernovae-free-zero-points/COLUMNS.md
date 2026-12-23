# Columns of the tables

ln B is the natural logarithm of p(supernovae | DESI, CMB; changing) / p(supernovae | DESI, CMB; constant). Negative favours a constant dark energy. Shares are fractions of 1. mmag = 0.001 magnitude.

**scores.csv**, one line for each choice: `group`, `choice`; `named_in_rule` (yes: named in the rule before the opening; no: made after it); `lnB_program1`, `lnB_program2`, `lnB_program3` with the CMB prior of Lodha et al. 2026; `lnB_DESI_CMB_prior_program1` and so on with DESI's own CMB prior. Empty: not computed with this program.

**mock_universes.csv**, artificial universes of the third program (3,000 in each line): `data` (which supernovae and which split), `truth` (constant, or changing with the given w0 and wa; "spread" means drawn from DESI + CMB), `median_lnB`, `observed_lnB`, `share_at_or_below_observed`, `share_below_minus_2.3`, `share_above_plus_2.3`. The last lines have an added error of calibration, in magnitudes.

**mock_scores.csv**: the 3,000 single scores for a constant (`lnB_if_constant`) and for a change drawn from DESI + CMB (`lnB_if_changing_as_DESI_CMB`), 20 survey codes. The lines of the two columns do not belong together.

**chi2_at_fixed_points.csv**: chi2 at given `w0`, `wa` minus chi2 of a constant, each with the other parameters at the best fit of DESI + CMB: `DESI_CMB`, `supernovae_20_codes`, `supernovae_11_telescopes`, `PanSTARRS` (Foundation and deep fields), `DES`, `all_with_20_codes` (DESI + CMB + supernovae).

**published_numbers.csv**: `data`; published fall of chi2 and significance in sigma; the same from the first program; fall of chi2 from the third.

**surveys.csv**: `survey_code` (IDSURVEY of the published lists), `survey` (name in the Pantheon+ release), `telescope_group` (our joining into 11), `light_curves` used, smallest, median and largest redshift.

**light_curves.csv**, the 3,010 light curves: `list`, `name` in that list, `survey_code`, `survey`, `telescope_group`, `zHD` (redshift for the Hubble diagram, from the list), `supernova` (our number; light curves of the same supernova have the same one, 2,882 in all: same place within 4 arcsec and same date of maximum within 20 days; between DES and the others within 15 arcsec of the host galaxy).

**binned_residuals.csv** and **binned_residual_curves.csv**: the points and curves of Figure 3. `residual_mmag`: fainter (positive) than the best constant model of DESI + CMB, after a zero point for the survey; `error_mmag` from the full covariance, correlated between the points.

**compressed_likelihood_codes.csv**: 33 nodes in ln(1+z) (`ln1pz`), `reference_distance_Mpc`, vector `b` and matrix `F0` to `F32`. chi2 = c - 2 x.b + x.F.x with x = 5 log10(distance / reference distance) and c = 2664.2033297938397. See `scripts/use_compressed.py`.

**paper_numbers.csv**: numbers printed in the paper from our programs: `key` used in the source of the paper, `value`, `log_file`, `text_in_log`. **typed_numbers.csv**: numbers typed by hand: the passage, its source and, where possible, a check.
