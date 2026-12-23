# Columns
All elements are measured from the centre of mass of the Solar System, ecliptic and equinox J2000. "Side of 2021": longitude of perihelion between 7 and 118.6 degrees.

## bodies.csv (28 bodies)
- body, name: designation; full name in the JPL database
- group: table of 2021 (11) / public before the cut-off, not in the table of 2021 (2) / later (main sample) (7) / Rubin 2026, one season (8)
- a_au, a_low_au, a_high_au: semimajor axis and the range that holds 95 per cent (from JPL's covariance; empty where JPL gives none)
- q_au, e, incl_deg, node_deg, peri_deg: perihelion distance, eccentricity, inclination, longitude of the ascending node, argument of perihelion
- varpi_deg, varpi_low_deg, varpi_high_deg: longitude of perihelion (node plus argument of perihelion) and its 95 per cent range
- on_2021_side: yes or no
- epoch_jd_tdb: epoch of the elements; H_mag: absolute magnitude
- arc_days, observations, first_obs, last_obs, condition_code: from JPL (condition code 0 is best, 9 worst)
- published: earliest possible date of publication, from batch numbers of the Minor Planet Center, or the circular or paper
- factor_for_cluster: factor of this body alone for the cluster of 2021 (searches since 2016, corrected for latitude); below 1 speaks against
- source: where the elements come from
- a_own_fit_au, q_own_fit_au, node_own_fit_deg, varpi_own_fit_deg: our orbit with the positions of the deposits (three bodies)

## rubin_2026.csv (8 bodies)
- first_seen, last_seen, arc_days, observations, a_au, q_au, incl_deg, node_deg, varpi_deg, on_2021_side: as above, from one season
- varpi_error_estimate_deg, a_error_estimate_au: our rough estimates (invented positions with the real number and arc, 0.1 arcsec each). For 2026 EZ127 the arc of 17 days leaves the direction open
- season_2027_from: first date when the body stands more than 100 degrees from the Sun before opposition
- opposition_2027, ra_opposition_deg, dec_opposition_deg, ecl_longitude_deg, distance_au, magnitude: date and place of opposition (good to about an arcminute for the longer arcs, much less for the shortest), distance from the Sun, magnitude
- varpi_with_archive_positions_deg, a_with_archive_positions_au: from our fit with the positions of the deposits

## factors.csv
Factor to 1 against the cluster of 2021 for each way to describe the searches, for the seven later bodies, with 2018 VM35, and with 2014 WB556 too. "raw": finds as they are; "lat-corr" or "latitude-corrected": divided by the density of ordinary bodies at that latitude.
