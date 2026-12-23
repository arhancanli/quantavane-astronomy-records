# Columns

Times are Modified Julian Dates (MJD). Magnitudes: larger is fainter. n = record number of the quasar in table 2 of Graham et al. 2015 (VizieR J/MNRAS/453/1562/table2). `kind`: `candidate` = one of the 111, `ordinary` = the comparison quasar with the same n.

## data/published_curves.csv (111 rows): the red curves of figure 8 of Graham et al. 2015
Curve: magnitude = mean_mag - half_amplitude_mag x cos(2 pi (t - date_of_maximum) / P_d); the date of maximum is a time of greatest brightness near the middle of the drawn curve.
- `name`, `ra_J2000`, `dec_J2000`, `z`, `V_2015`, `period_2015_d`, `logMBH_2015`: name, position, redshift, median V magnitude, period in days, logarithm of the black hole mass in suns, copied from the VizieR table (empty = none given there)
- `P_d`, `date_of_maximum_MJD`, `date_of_maximum`, `half_amplitude_mag`, `mean_mag`: first reading (least squares on the red pixels, period free). These are the values tested in the paper
- `P_second_d`, `date_of_maximum_second_MJD`, `half_amplitude_second_mag`, `mean_mag_second`: second reading (ridge of the red line)
- `date_of_maximum_with_2015_period_MJD`, `half_amplitude_with_2015_period_mag`: first reading with the period held at `period_2015_d`
- `curve_start_MJD`, `curve_end_MJD`: ends of the drawn curve
- `LINEAR_points`: 1 if the panel shows points of the LINEAR survey
- `gaia_dr4_source_id`, `ztf_oid`: the objects used in Gaia DR4 and ZTF (r filter)
The error of the reading is negligible (0.001 cycle). The error of the published period is not: see forecast_draws.csv and section 2 of the paper.

## data/lightcurve_summary.csv (216 rows)
- `G_mag`: `phot_g_mean_mag` of `gaiadr4.gaia_source`
- `gaia_transits`: number of transits with a G flux in `epoch_photometry` of Gaia DR4 (`g_obs_time`, `g_flux`, `g_flux_error`); `ztf_points`: number of ZTF r measurements used
- `gaia_bins`, `ztf_bins`, `first_bin_MJD`, `last_bin_MJD`: the averages over 10 days after MJD 56860
- `flicker_mag`, `flicker_days`: size and damping time of the damped random walk fitted to the later data without any wave; `extra_noise_gaia_mag`, `extra_noise_ztf_mag`: extra error added to each average. `..._gaia_only`: the same from Gaia alone

## data/binned_curves_10day.csv (29,658 rows)
`survey` (gaia: G band; ztf_r), `MJD`, `change_mag` (average minus the median of the survey's curve), `error_mag`. Made from Gaia DR4 epoch photometry and ZTF light curves; the single measurements are at the Gaia archive and at IRSA.

## data/forecast_draws.csv (200 rows for each candidate)
Curves that fit the old points, with flicker, drawn by the first program: change = -a cos(2 pi f (t - T)) - b sin(2 pi f (t - T)), T = `date_of_maximum_MJD`.

## data/kept_by_foustoul_2025.csv
The 26 of the 111 in table B.1 of Foustoul et al. 2025.

## results/
- `first_program_simulated_classes.csv`: made-up classes in the first program. `light_curves`: sine = steady clocks, drw = damped random walk only, steep = steeper flicker only. `F` as in the paper; `mixture_share`, `fraction_excluded_at_ln_minus3`, `fraction_above_10_to_1`: the second statistic that the paper does not use
- `first_program_other_numbers.csv`: single numbers of the first program that need the original light curves
- `star_control.csv`: the control with 14 long-period stars
- `check_program_scores.csv`: eight versions for each quasar (`true_phase` = 1 for the true one). `ln_factor`: natural logarithm of the odds, clock against flicker; `in_phase_num` / `in_phase_den`: slope of the later on the forecast light change; `quarter_num` / `quarter_den`: the same a quarter of a cycle off. **These scores are for the group. They are not verdicts on single quasars**: false phases pass as often as true ones
- `check_program_simulated_classes.csv`: made-up classes in the check program. `world`: steady; half (half size); am (size changes); saw (saw-tooth); drift (period drifts); coh3 (phase wanders, in step for three cycles); red / low (flicker 1.5 / 0.6 times as strong); halfcoh (half size and three cycles); halflow (half size, weak flicker); drw, steep (flicker only). Then slope, number above 10 to 1, and for the middle of the old data, February 2017, November 2022 and August 2025: typical phase error in cycles, mean cosine of the phase error, share with more than a quarter of a cycle
- `check_program_after_2020.csv`: version 0 true, 1 to 20 false phases, only data after MJD 58868
- `flicker_as_regular.csv`: 1,200 curves of pure flicker for each candidate: share that fits a sine wave as well as the published one, and their number of cycles
- `phase_against_crts_fits.csv`: phase of the curve read from the figure minus phase of the fit of Jadamba (2026) to CRTS data, and ratio of the sizes
- `blind/`: the sealed scores and the key of the blind test, byte for byte
