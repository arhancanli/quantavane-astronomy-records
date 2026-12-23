# 260 open planet candidates that are pairs of stars in Gaia DR4

Version 2, 23 December 2026. Arhan Canli, Quantavane, Dubai. Preprint, not peer reviewed.

**Changes against version 1.** Version 1 said that all star masses come from a table for main-sequence stars. That was wrong: for 95 of the 260 the program had assumed a mass (1.3 +- 0.3 solar masses for 70 evolved stars, 1.1 +- 0.3 for 25 stars without a good parallax or colour). The new column `m1_from` says which. Five of these candidates pass the limit of 80 Jupiter masses by less than 3 percent and are marked: EPIC 201299088.01, TOI-162.01, TOI-2038.01, TOI-2891.01 and TOI-7093.01. Five others have a further Gaia orbit with an unrelated period; the remarks now say so. The 260 rows are the same as before.

**Claim.** 260 planet candidates of Kepler, K2 and TESS that were still open on 23 December 2026 have an orbit in Gaia DR4 with the period of the transits, a conjunction at the time of the dips and a companion above 80 Jupiter masses (two sigma). The dips are eclipses in a pair of stars and not transits of a planet. The candidates belong to 256 stars.

**What is not claimed.** We did not discover these pairs. The orbits are Gaia's, the match is ours. The same test was published for TESS objects of interest by others earlier in December 2026 (Stinga, Daniel, Semedo) and for two Kepler candidates by Ake. All 137 TESS objects of interest in our table are in the lists of Stinga or Daniel. The part that is not in these lists is 105 candidates: 80 community candidates, 22 of K2 and 3 of Kepler, and 75 of these were known binaries from older sources. For 12 candidates we found nothing earlier. SIMBAD could not be searched, so this is not a proof that nothing exists.

**Files**

- paper.pdf: the paper (preprint, not peer reviewed)
- table1_pairs_of_stars.csv: the 260
- table2_star_or_brown_dwarf.csv: 31 candidates whose companion may be a brown dwarf
- table3_opposite_conjunction.csv: 46 candidates in which the companion is behind the star at the dip
- table4_left_out.csv: 23 candidates that we do not claim, with the reasons
- COLUMNS.md: what every column means
- input/: the data from which the tables are made
- make_tables.py: makes the tables and numbers.json from input/
- check_tables.py: computes period, time, mass and side again from the Gaia orbits, and counts the decoys
- check_tables_output.txt: what it printed

**How to check it.** Only Python 3 is needed:

    python3 make_tables.py
    python3 check_tables.py

The last line must be "RESULT all rows agree". To check one star by hand, look up its gaia_dr4_id in the table of two-body orbits of the Gaia archive and compare the period with the listed one.

**Limits**

- Everything rests on the Gaia orbits. If one is wrong, the row is wrong.
- For 73 of the 260 another star in the aperture is bright enough to make the dip.
- For 95 of the 260 the mass of the star is assumed. If all of them had 0.9 solar masses, 8 would move to the list of possible brown dwarfs.
- For 13 of the 260 it is not known which of the two stars is in front at the dip.
- Only 85 confirmed planets have an orbit in DR4, so the rate of errors for real planets is weakly tested (none of the 85 was called a star).
- A planet with another period around the same star is not excluded.

**Licence.** CC BY 4.0. Please also acknowledge Gaia, ExoFOP and the NASA Exoplanet Archive as in the paper. The work was done with the help of an AI system, as stated in the paper.
