# How many cool giant planets can have rings like Saturn's? A limit from their sizes

Author: Arhan Canli, Quantavane, Dubai (arhan@quantavane.com). 24 December 2026. Preprint, not peer reviewed. Licence: CC BY 4.0.

**The question.** A ring makes a planet look larger when it passes in front of its star. If many giant planets had rings as large and as opaque as Saturn's, many would look too large for their mass. How many can there be?

**The answer.** Among the 60 known transiting giant planets of 0.3 to 13 Jupiter masses with periods above 15 days, a measured mass and little heating by the star, none stands out. At most about 7 per cent of them (95 per cent limit) carry a ring that blocks light as Saturn's does out to 2.27 planet radii, if ring directions are random with tilts above 20 degrees. This is an upper limit. No ring was found.

**What to keep in mind.**
- Ice cannot survive near any of these planets. Such rings would have to be of rock. For rings that end where rock can still form them, the limit is 10 per cent; if only the 35 planets count that may have kept their tilt, 16 per cent; for the 13 planets where a full copy of Saturn's rings and a lasting tilt are both possible, 29 per cent.
- The limit is for planets with a measured mass. If 25, 50 or 75 per cent of all ringed planets were lost before their mass was measured, it is 8.6, 12.4 or 22 per cent.
- Nothing is said about thin rings, rings near the plane of the orbit, or planets below 0.3 Jupiter masses.
- The relation between mass and radius is tied to 52 hot giants, whose tilts the tides of the star have removed. Without them there is a second solution in which all planets have rings.

**What went wrong on the way.** A second test, with the shapes of the transits, failed its controls. Its limit of 9.0 per cent and the combined limit of 4.8 per cent are withdrawn. All that remains of it is a limit of about 22 per cent. TOI-6806 b, which we first took for a planet that is too large, is a star. The size test was not blind: 28 radii had been seen before the rule was written. The rule was amended five times. Sections 6 to 8 of the paper tell how.

**Earlier work.** Searches for rings in the shapes of transits: Heising et al. 2015, Aizawa et al. 2017 and 2018, Hatchett et al. 2018, Lecavelier des Etangs et al. 2017, Umetani et al. 2025, Devine 2026. Sizes and densities as a sign of rings: Zuluaga et al. 2015 and 2026, Piro and Vissapragada 2020, Akinsanmi et al. 2020, Ohno and Fortney 2022, Zhu and Liu 2026. Rings of rock close to a star: Schlichting and Chang 2011. We found no earlier limit from sizes at long periods.

## Files
| file | content |
|---|---|
| paper.pdf | the paper |
| paper/ | its LaTeX text and figures, used by the number check |
| data/planets.csv | the 60 planets and the 52 control planets, with the values used, the results for each planet and the paper behind it |
| data/checked_values.csv | radii and masses compared with the papers |
| data/limits_by_ring_size.csv | 95 per cent limits (as shares) for rings with another outer edge and another opacity |
| data/posterior.csv | probability of the share, with and without the control planets |
| data/catalogue_rows.csv | the rows of exoplanet.eu (23 December 2026) from which the samples are taken |
| data/shape_test.csv, data/shape_odds.json, data/targets.csv | the shape test: results, odds of quiet stretches and planted rings, target list |
| data/tess_candidates.csv | period, radius and status of the TESS candidates, for the count in Section 6 |
| rule/ | the rule as written before any light curve was opened, its five amendments, checksums |
| code/ | all programs |
| logs/ | their output |

## Columns of data/planets.csv
name; group (cool: the 60 planets, control: the 52 hot giants); period_d (days); mass_MJ, radius_RJ (Jupiter units) with relative errors mass_err_rel and radius_err_rel; flux_earth (starlight, Earth = 1); a_AU (distance from the star); eccentricity; impact_parameter; star_mass, star_radius (Sun = 1), star_teff (K), star_age_Gyr, star_feh. For the 60 planets also: offset_sigma (distance from the relation in units of scatter and error); ring_odds (how much better a ring fits than no ring); limit_without (the 95 per cent limit if this planet is left out); black_ring_K (temperature of black ring particles); rock_ring_edge (largest ring of rock with 2.5 g/cm3, planet radii); tilt_time_Gyr (time in which tides remove a tilt, for Q/k2 = 100000); tilt_lasts; full_ring_possible (rock_ring_edge at least 2.27); paper (arXiv number or DOI), paper_title; paper_values_checked; catalogue_entry_updated. Empty: not known.

Columns of data/limits_by_ring_size.csv: outer_edge (planet radii; inner edge 1.24, for 1.3 it is 1.0); const0.3, const0.5, const1.0: the ring blocks 30, 50, 100 per cent of the light at every angle; faceon0.3, faceon0.5: the same seen from above, more when seen at an angle.

Columns of data/shape_test.csv: id, name, period_d, radius_RJ, transits, signal_to_noise, noise_factor, ln_odds_ring (positive: a ring fits better), highest_ln_odds_quiet (highest value in quiet stretches of the same star), directions_excluded_3sigma (share). V1298 Tau e and K2-309 Ae are the same planet.

## Running the programs
Python 3.10 or later with numpy, scipy, pandas and matplotlib. The number check needs only Python itself:

    python code/check_numbers.py

| program | what it does |
|---|---|
| third_sample.py, third_size.py | program 3: the samples and the size test. Used by the next ones |
| third_run1.py, third_run2.py | program 3: checks of the relation; control planets, rings of rock, tides, lost planets, thresholds, ring sizes |
| third_where.py, third_influence.py | program 3: planets where a full ring of rock is possible; weight of each planet |
| second_control.py | program 2 with the control planets (some minutes); second_keyA.py is its first form, without them |
| first_control.py | program 1 with the control planets; rings_keyA.py is the size test as the rule asks |
| make_figures.py | figures of the paper |
| rings_*.py, ringprep.py, ringfit.py, ringlib.py | program 1: shape test. They fetch light curves of TESS and Kepler and values of Gaia, and read copies of the planet table of the NASA Exoplanet Archive (ps.csv) and of the TESS list (toi.csv). These are not included |
| third_shape.py, third_plant.py | program 3: check of the shape test |
| gaia_toi6806.py | the Gaia orbits of TOI-6806 (needs the network) |

The programs whose names begin with third_ or second_control start from any folder. The others start in the top folder, and program 1 needs its small C part: `cc -O3 -shared -fPIC -o code/rings_lc.so code/rings_lc.c -lm`. "Key A" and "key B" in the rule and in some programs are the size test and the shape test.

## Sources
Planets: Extrasolar Planets Encyclopaedia, exoplanet.eu (Schneider et al. 2011), and the papers named in data/planets.csv. Gaia DR3 and DR4: ESA/Gaia/DPAC. Light curves: TESS and Kepler, Mikulski Archive for Space Telescopes. List of TESS candidates: TESS mission and its follow-up programme. The ring model was compared with the open program JoJo. Please cite these sources if you use the values.

The work was done with the help of Claude (Anthropic), an AI system, as stated in the paper.
