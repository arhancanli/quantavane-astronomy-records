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

## tables/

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
