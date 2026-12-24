# What the columns mean

Times called `bjd_tdb` are Barycentric Julian Dates in Barycentric Dynamical Time. Half amplitude means half of the way from faintest to brightest of a fitted sine wave.

## data/

**curve_a_sNNN.csv** (program A, one file for each TESS sector)
- `bjd_tdb_minus_2457000`: middle of the frame
- `flux_e_per_s`: light of the star about its running mean of about one hour, electrons per second. A wave of 47.9 min comes out 1.20 times too large in the 200 s sectors, 1.15 in the 600 s sectors and 0.53 in sector 7, through this filter and the length of the frame; the results are corrected for it.

**curve_b_sNNN.csv** (program B)
- `bjd_tdb_minus_2457000`: middle of the frame
- `flux_e_per_s`: light of the star about its running median of half a day, electrons per second
- `weight`: relative weight (1/scatter) of the point

**gaia_epochs.csv** (Gaia DR4 epoch photometry of the star)
- `band`: G, BP or RP; `bjd_tdb`; `mag`: magnitude as given by the archive (DR4 zero points: G 25.6237, BP 25.3313, RP 24.7747); `e_mag`: error from the flux error

**ground_epochs.csv**
- `survey`: DECam (NOIRLab Source Catalog DR2, table meas) or SkyMapper (DR4, table photometry); `band`; `bjd_tdb` (for DECam the time in the catalogue, for SkyMapper the middle of the exposure); `mag`: `mag_auto` or `mag_psf`; `e_mag`; `exposure`: name of the DECam exposure

**neowise.csv** (NEOWISE-R single exposures within 3 arcsec)
- `mjd_utc`: middle of the exposure; `w1mpro`, `w2mpro`: magnitudes at 3.4 and 4.6 micrometres; `w1sigmpro`, `w2sigmpro`: errors ("null" = upper limit); `cc_flags`: contamination flags; `qual_frame`: quality of the frame; `nb`: number of blended sources in the fit

**neighbours.csv** (Gaia DR3 stars within 190 arcsec; the first row is the star itself)
- `gaia_dr3_source_id`, `ra`, `dec` (degrees, epoch 2016.0), `g_mag`, `bp_rp`, `parallax_mas`, `ruwe`, `distance_arcsec`

**gaia_tables.json**: the rows of the star in the Gaia tables named in the paper (DR2, DR3, DR4) with ESA's descriptions of the tables and columns

**xray.json**: the rows of the star in eRASS1 (main catalogue) and in the ROSAT Faint Source Catalogue

**vsx_2deg.csv** (Variable Star Index, stars with periods below 0.16 d within two degrees)
- `distance_deg`, `name`, `type`, `max_mag`, `period_d`

**xp_star_mean_spectrum.csv**: the mean BP/RP spectrum of the star as Gaia DR4 delivers it (coefficients, errors, correlations; product MEAN_SPECTRUM_XP)

**xp_coefficients.csv**: `source_id` (Gaia DR4) and the coefficients of the mean BP and RP spectra of the star and all comparison stars

**xp_stars.csv**: the same stars
- `class`: star; IP = intermediate polar, polar, DN = dwarf nova (Ritter and Kolb); CV = cataclysmic variable with SDSS spectrum; "unfitted DQ" = called DQ by Vincent et al. without a temperature; AM CVn = helium binary; DQ, DA, DC, DB = white dwarfs; `class_from`: source of the class
- `g_mag`, `bp_rp`, `parallax_mas`, `parallax_error`: Gaia DR4; `bp_measurements`, `rp_measurements`: samples in the mean spectrum; `bp_useful_bases`, `rp_useful_bases`: number of basis functions that Gaia calls relevant

**xp_spectra.csv**, **xp_spectra_short.csv**: calibrated spectra, W per square metre per nm; column f656 = flux at 656 nm. "short" uses only the useful basis functions.

**xp_epochs_rp.npz**: red (RP) spectra of the single visits of six stars: `w_ID` nominal wavelength in nm, `f_ID` electrons per second, `e_ID` errors, `t_ID` time as given by Gaia

**xp_before_rule.txt**: the comparison stars at hand when the rule was written

**gaia_h_alpha.csv** (Gaia DR4, table ap_xp and ap_emission)
- `ew_h_alpha_nm`, `ew_error_nm`: width of H alpha measured by Gaia, negative = emission; `probability_emission`; `emission_class`: class in Gaia's table of emission-line stars

**dq_stars.csv**: the 601 stars called DQ by Vincent et al. (2024)
- `gaia_dr3_source_id`; `p_dq`, `teff_k`, `mass_msun`: from that catalogue (empty = no fit); `g_mag_dr4`, `bp_rp`, `parallax_mas`, `parallax_error`: Gaia DR4; `abs_mag_g`: absolute magnitude, not corrected for dust; `vsx_name`, `vsx_type`: entry in the Variable Star Index (only looked up for stars without a temperature)

**white_dwarf_catalogues.json**, **gaia_spectrum_tables.json**: the rows of the star in the white dwarf catalogues, in SIMBAD and in Gaia's tables on the spectrum

## tables/

**xp_indices.csv**: for every spectrum the strength of H alpha and H beta (`index_...`), the same in scatters of the white dwarfs (`z_...`), at three places without a line (`z_570`, `z_720`, `z_788`), and the test of the whole shape (`shape_cv_minus_dq`: above 0 = like an accretor)

**maxima_2027.csv**
- `cycle`: count E of the ephemeris; `bjd_tdb`; `utc_geocentre`: UTC at the centre of the Earth
- `height_deg_SITE`: height of the star above the horizon; `good_SITE`: 1 if the star is above 30 degrees and the Sun below -18 degrees. Sites: Chile = La Silla, South_Africa = Sutherland, Australia = Siding Spring

**nights_2027.csv**
- `evening_date`: date on which the night begins at the site; `from_utc`, `to_utc`: time with the star above 30 degrees and the Sun below -18 degrees; `hours`; `maxima`: number of maxima in that time; `first_maximum_utc`, `last_maximum_utc`

**known_accretors.csv** (Ritter and Kolb, final edition 7.24, only objects whose class has no question mark)
- `name`, `other_name`; `class`: IP = intermediate polar, polar, DN = dwarf nova
- `gaia_dr4_source_id`, `g_mag`, `bp_rp`, `parallax_mas` (only if larger than five times its error), `abs_mag_g` (not corrected for dust): Gaia DR4, nearest star within 4 arcsec, or a star more than 3 magnitudes brighter in the same circle (EX Hya, which moves fast, was matched by hand)
- `xray_flux`: eRASS1 main catalogue, 0.2 to 2.3 keV, erg/s/cm2; `xray_distance_arcsec`: distance of the match, at most 10
- `log_fx_fo`: log10(flux) + G/2.5 + 5.37; `hardness`: (P2+P3-P1)/(P1+P2+P3) from the net counts in 0.2-0.5, 0.5-1 and 1-2 keV
- `orbit_min`; `spin_min`: the "additional period" of the catalogue for intermediate polars, minutes

## results/

- `a_clock.json`, `b_clock.json`: frequencies `f` (per day), errors `e_f`, half amplitudes `amp` (electrons per second), times of maximum, early (-) or late times `omc_s` (seconds); `alias`: the frequency in each sector for 47.90 min (`true`), 215 s and 187 s; `lines`: mean frequency, error, chi2 per degree of freedom; `readings`: spin and orbit in minutes
- `b_rest_spectrum.npz`: spectrum of what is left after the clock, summed over seven sectors
- `b_place.json`: place of each wave in the picture; `off_arcsec`: distance from the star; `nearest_star_sigma`, `g16_star_sigma`: distance from the two neighbours in standard errors; `sum3`, `sum5`: half amplitude in sums of 3 x 3 and 5 x 5 pixels
- `b_extra.json`: light at the slower spins of the two-pole readings; drift of the second wave
- `b_gaia_periods.json`: largest half amplitude in TESS at the two periods listed by Gaia
- `phase_other.json`: test of the clock in other telescopes; `as_good`: how many of 4,000 random frequencies explain the data as well
- `known_accretors.json`: comparison with known systems (16, 50 and 84 per cent points)
- `xp_lines.json`: line strengths by kind of star; `median_wd`, `scatter_wd`: middle and scatter of the white dwarfs; `z_star`: the star in scatters; `share_z5`: share of each kind above 5
- `xp_checks.json`: checks added after the frozen measurement; `xp_star_errors.json`: formal errors
- `xp_split.json`: excess at H alpha and its error in all visits and in the two halves
- `xp_cards_1.png`, `xp_cards_2.png`, `xp_cards_marks.csv`, `xp_cards_key.csv`, `xp_cards_marks.time`: the cards read without names, the marks (E emission, N none, U unsure), the key, and time and checksum of the marks
