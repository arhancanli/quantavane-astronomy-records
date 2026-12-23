# False companions of nearby white dwarfs in Gaia DR4 from invalid radial velocities

Arhan Canli, Quantavane, Dubai. 23 December 2026. Preprint, not peer reviewed. The paper is `paper.pdf`.

## In plain words
When a star passes near the Sun, its distance changes, and so its speed on the sky seems to change. The Gaia team removes this effect with the star's velocity towards or away from us. For five nearby white dwarfs the fourth Gaia release (DR4) used a velocity of several hundred kilometres per second that the same release marks as not valid. This puts a false bend into the path of the star, and the bend was then read as a companion:

| Star | Gaia DR4 number | What DR4 published | Velocity used (km/s) | Velocity from the positions (km/s) |
|---|---|---|---|---|
| Stein 2051 B | 470826482637310848 | planet candidate, 2011 days | +950.9 | +39 +- 8 |
| van Maanen 2 | 2552928187080872832 | planet candidate, 6.2 days, and an acceleration | +902.5 | -13 +- 4 |
| EGGR 199 | 1711005951573009792 | planet candidate, 1896 days | +746.3 | -156 +- 20 |
| LP 783-3 | 5717278911884258176 | poorly constrained orbit (supplementary table) | +743.1 | +24 +- 16 |
| G 99-47 | 3320184202856435840 | acceleration | -414.0 | -62 +- 44 |

These published orbits and accelerations should not be used. It is a rare case in an enormous catalogue, and for four of the five stars another table of DR4 already has the right velocity.

The cause was named before us for EGGR 199 (SkyDex, 10 December) and van Maanen 2 (SkyDex, 15 December). T. Sarin showed on 5 December that the raw positions of Stein 2051 B hold only the pull of its partner star. The paper has a table of who said what first.

The second part is a limit: among 349 nearby white dwarfs there is no confirmed planet of 2 to 13 Jupiter masses with a period of 1 to 6 years. A SkyDex entry of 15 December gives a stronger limit for heavy planets.

## Check it yourself
- `python fit_five_stars.py` fits the raw positions of the five stars (needs numpy).
- `python check_numbers.py` compares every number in the paper with the tables (needs numpy and pandas).

## Files
- `five_stars.csv`: all numbers of the five stars. Velocities in km/s, accelerations in mas per year squared, misfits as robust chi-square.
- `positions_five_stars.csv`: the raw DR4 positions along the scan, one line per CCD measurement (source: ESA, Gaia DR4 epoch astrometry).
- `velocity_profiles.csv`: the curves of Figure 1. `eggr199_orbit_refits.csv`: orbit of EGGR 199 fitted again at three velocities.
- `tested_solutions.csv`: every DR4 solution with an unpublished or invalid velocity that matters. `scan_log.txt`: output of that search with its controls.
- `limit_stars.csv`: the 349 stars, the share of artificial planets found (both programs) and the strongest signal. `limit_injections.csv.gz`: all artificial planets of the second program. `blind_test.csv`: the 40 hidden planets. `control_stars_second_half.csv`, `limit_log.txt`: controls.
- `numbers.csv`: every number in the text with its file. `literature_numbers.csv`: numbers typed by hand, with their source.
- `code/`: the programs. They expect the DR4 files in the folders named in them; local paths are shortened.
- `tex/`: source of the paper.

Licence: text and tables CC BY 4.0, programs MIT. Gaia data: ESA/Gaia/DPAC. The work was done with the help of an AI system, as stated in the paper.
