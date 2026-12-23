# Columns

Tables 1 to 4 are plain CSV files with one line per planet candidate. An empty cell means "not listed" or "does not apply".

| column | meaning |
|---|---|
| candidate, list, star, tic | name of the candidate, its list (KOI, K2, TOI, CTOI), its star, TIC number(s). K05850.01 is KOI-5850.01 |
| same_star_as | other candidates in this release on the same star |
| disposition | status in the list on 23 December 2026 (PC planet candidate, APC ambiguous, CANDIDATE) |
| ra_deg, dec_deg | listed position, J2000, degrees |
| gaia_dr4_id | Gaia DR4 source with the orbit |
| period_d, epoch_bjd | listed period and mid-time of the dips |
| gaia_period_d, gaia_period_error_d, orbit_type | period of the Gaia DR4 orbit, its error, type of solution |
| time_offset_cycles, time_offset_error_cycles | dip minus nearest allowed conjunction in units of the period, and its error. In table 3 the conjunction with the companion behind |
| m1_sun | mass of the visible star used in the rule, solar masses |
| m1_from | main-sequence table: from Gaia magnitude, colour and parallax, error 20 percent. assumed, evolved star: 1.3 with an error of 0.3. assumed, no good parallax or colour: 1.1 with an error of 0.3 |
| m2_sun, m2_low_sun, m2_high_sun | companion mass: best value, lower and upper two-sigma limit, for a dark companion seen edge-on |
| direction_known_from | how it is known that the companion is in front at the dip: Gaia velocity orbit, own fit (to the single Gaia velocities at the listed period and time, above five sigma), both, or not known |
| depth_ppm, depth_corrected_ppm | listed depth, and depth after correction for other stars in the aperture |
| full_eclipse_depth_ppm | depth if a main-sequence star of the companion's mass crossed the star fully |
| duration_h | listed duration in hours (values listed in days were converted) |
| grazing_duration_h | longest duration of a grazing eclipse with this depth |
| very_shallow | yes: depth below 5 percent of a full eclipse |
| companion_light_share, light_test | table 3: largest share of the light the companion can give, and whether it is enough for the dip (30 percent allowed) |
| spectra_remark | remark of ground-based observers on ExoFOP: velocities in phase or out of phase with the dips |
| other_star_bright_enough, star_within_4arcsec | another Gaia star in the aperture bright enough to make the dip; any star within 4 arcsec |
| earlier_knowledge | known, December 2026 list only, DR3 orbit only, half known, nothing found |
| earlier_source | where this was found |
| gaia_dr3_orbit_same_period | yes: Gaia DR3 already had an orbit with this period |
| december_2026_lists | lists published in December 2026 that contain the candidate |
| remark | sentence on anything unusual; in table 4 the reason for leaving the candidate out |

Files in input/

- candidates_360.csv: everything known about the 360 tested candidates. Further columns: rule_verdict (STAR passes; SUBSTELLAR passes with a lower mass limit between 13 and 80 Jupiter masses; BACK opposite conjunction; T-DIFF wrong time; PERIOD-ONLY time error too large; P-DIFF period error too large; NO-ORBIT orbit star more than 2 arcsec away; MAG brightness differs), conjunctions_allowed (1 or 2), conflict_velocity (moved to table 3 by the later velocity check), K_over_error and axis_over_error (significance of the orbit), own_fit_K_kms (positive: companion in front), central_duration_h, note_quotes_dr4, stinga_time (side of the star in Stinga 2026), others_say_behind.
- gaia_dr4_orbits.csv: the Gaia DR4 two-body orbits of these stars, columns as in the Gaia archive.
- blind_test.csv: the 5826 objects of the blind check with the answers. shift: relative change of the period, or shift of the time in cycles.
- list_sizes.csv: number of open candidates in the lists.
