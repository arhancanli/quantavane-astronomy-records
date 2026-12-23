# Columns
Rates are fractions of the period per year; a negative rate means a shrinking orbit. Errors are one standard error.
- `tables/bulge_all_rates.csv.gz`: OGLE name; period in the catalogue, days; rate from the first measurement; its error. All 174,133 usable pairs.
- `tables/bulge_counts_by_period.csv`: limits of the period bin; usable pairs; number of shrinking and lengthening pairs above 1, 2, 3 and 5 millionths per year at five standard errors.
- `tables/bulge_fast_pairs.csv`: name; position (J2000); OGLE type (C contact, NC not in contact, ELL ellipsoidal); I magnitude; period, days; rate and error of the first measurement; rate and error from the raw curves (second program, empty if it found no period); confirmed by two periods (1 yes); confirmed with one count of orbits 2001-2024 (1 yes, used in the paper); scatter of the season times, in orbits; two unequal minima seen in both phases (1 yes); size of the difference between the two halves of the orbit relative to the main wave; amplitude, magnitudes.
- `tables/random_sample.csv`: name; period group; type; magnitude; period; usable (1 yes); rate and error from the raw curves (only for stars whose OGLE-IV curve was measured); 1 if significant at five standard errors with one count of orbits.
- `tables/disk_fast_pairs.csv`: as the fast pairs of the bulge, but from OGLE-IV season times alone; confirmed (1 yes); seasons; scatter of the season times, in orbits.
- `tables/disk_counts.json`: disk stars scanned, usable, able to show 3 millionths per year, and the counts at 0.2-0.5 d.
- `tables/speeding_up_or_down.csv`: name; period; rate at the middle of the data; its error; change of the rate per year; its error; seasons. For a shrinking orbit a negative change means faster shrinking.
- `data/quoted_numbers.csv`: numbers in the text that are not counted here, with their source.
