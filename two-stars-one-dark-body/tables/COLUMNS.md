# Columns

Times are Julian dates on the barycentric scale of Gaia (TCB); `time_days` counts from J2017.5 = JD 2457936.875. Dates are rounded to the day.

## tables/orbits.csv
`star` Gaia DR4 number; `quantity`, `unit`; `gaia`, `gaia_error` from `nss_multiple_orbits` or `nss_two_body_orbit`; `program1`, `program2` best values; `low95`, `high95` range of the Markov chain of program 2 (2.5 and 97.5 per cent); `boot_low95`, `boot_high95` the same from the bootstrap over visits. For star 743703484570197760 the outer period, eccentricity and size have no upper end; the ranges only show how far the chain went (limit 100,000 days).

## tables/hidden_star_tests.csv
One row for the dark body and one for each hidden star that could make the same wobble. `mass_suns` third star; `share_of_light_G` its share of all light in G; `R` ratio of the inner orbit in the positions to the one in the velocities; `chi2_velocities`; `chi2_velocities_freed` the same with six further numbers freed inside their errors in favour of the star; `chi2_mean_spectrum`; `brighter_mag` magnitudes above the brightest star alone.

## tables/artificial_triples.csv
`third_body`, `mass_suns`, `tried`, `called_dark`, `median_mass_seen_jupiter`, `median_velocity_excess_sigma`; `struck_*` how many systems each test rejected (mass above 80 Jupiter masses; velocities more than 3 sigma too scattered; inner orbit; more than 0.35 mag too bright).

## tables/velocity_extremes.csv
`orbit` pair or outer body; `extreme` maximum or minimum; `date`, `JD`; `date_error_days` one sigma; `velocity_km_s` for the pair including the mean velocity of the system, for the outer body relative to it (sign may be reversed).

## tables/expected_velocities_*.csv
`pair_velocity_km_s` velocity of the brighter star from the inner orbit, with the mean velocity; `pair_velocity_error` one sigma; `outer_velocity_dark_body_km_s` to be added or subtracted; `outer_low_16`, `outer_high_84` range that holds 68 per cent.

## tables/numbers_from_elsewhere.csv
Numbers of the text that are names, definitions, dates or literature values, or our own numbers rounded by hand. `value_key` names the value and the range in which it must lie.

## data/positions_*.csv (Gaia DR4 `epoch_astrometry`, one row per CCD)
`transit_id` number of the passage; `time_days` time of the passage at the barycentre, decoded from `transit_id` and `obs_time_bary_corr`; `scan_pos_angle` position angle of the scan (degrees); `parallax_factor_al` parallax factor along the scan; `centroid_pos_al` along-scan coordinate w of the image centre in the local plane (mas); `centroid_pos_error_al` its standard error (mas); `used_by_agis_al` 1 if Gaia's own solution used this CCD.

## data/velocities_*.csv (Gaia DR4 `rvs_epoch_parameters_single`)
`radial_velocity`, `radial_velocity_error`, `vbroad` line broadening (km/s); `rv_validity_flag` 1 if Gaia calls the velocity valid.

## data/quiet_star_positions.csv
Means per passage for quiet stars near each target: `near_star`, `source_id`, `time_days`, `scan_angle_rad`, `parallax_factor`, `position_mas`, `position_error_mas`.

## data/mean_spectra.csv (Gaia DR4 `rvs_mean_spectrum`)
`wavelength_nm`; flux and error (normalised) of both stars and of the quiet stars used as templates.

## data/comparison_stars_dr4.csv, data/comparison_stars_dr3_2mass.csv
Nearby normal stars for the brightness test, columns as in `gaia_source`: `parallax` (mas), `phot_g_mean_mag` G-band mean magnitude, `bp_rp` colour, `mh` stellar metallicity (dex), `rvs_spec_sig_to_noise`; `j_m`, `h_m`, `ks_m`, `ph_qual` from 2MASS. The DR4 list stops at 9,000 stars by the limit of the query.

## data/gaia_archive_rows.csv
Every row of the Gaia tables that the paper uses: `table`, `source_id`, `row` (for tables with several rows per star), `column`, `value`, `unit`, `description` (ESA's own text; empty where the archive gave none).

## data/known_objects.csv
Other bodies around pairs: `mass_jupiter`, `mass_note`, `outer_period_days`, `pair_period_days`, `status` (published; gaia; deposit = candidate in a deposit of December 2026), `source`.

## data/search_ratios.json
Counts found and expected of the three comparisons in Section 6 of the paper. None is a measurement of how common such bodies are.
