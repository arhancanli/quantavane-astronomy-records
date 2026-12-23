# Fast shrinking orbits outnumber fast lengthening ones almost three to one among close pairs of stars with periods of 0.5 to 1.6 days

Version 2, 24 December 2026 (changes: the limits of the splits by brightness and amplitude are printed as they were used, 17.568 and 0.207 mag, the medians, instead of 17.6 and 0.21; no count and no result changes).

We compared the periods of 174,133 close pairs of stars in the Galactic bulge in 2001-2009 and 2010-2024 (OGLE survey). At periods of 0.5 to 1.6 days 793 orbits shrink and 284 lengthen by more than three parts in a million per year (2.8 +- 0.2). At 0.2 to 0.5 days the two numbers are equal. A random sample measured by a second program and a test in the Galactic disk agree. An excess was seen before by Pietrukowicz et al. 2017 in a much smaller sample. The likely cause is gas that flows from the heavier to the lighter star. This is not a list of coming mergers, and no dates are given.

- `paper.pdf`: the paper (preprint, not peer reviewed).
- `COLUMNS.md`: what the columns of the tables mean.
- `tables/`: rates of all usable pairs, the fast pairs with both measurements, the random sample, the disk, the change of the rates.
- `rule_random_sample.md`, `rule_disk.md`: the rules written before the counts.
- `code/analyse.py` makes every number and the figure from the tables, `make_paper.py` writes them for the text, `check_numbers.py` counts again and checks every number in the text. These three run as they are (Python 3 with numpy and matplotlib).
- The other programs in `code/` made the tables from the OGLE light curves: `scan_ogle.py`, `lc.py`, `first_list.py` (first measurement), `second_timing.py`, `second_random_sample.py` (second program), `disk_first.py`, `disk_second.py` (disk). They are given for reading; they expect the OGLE catalogue files in a folder named by the variable WORK and take hours.

Rates above 1e-5 per year in the column of the first measurement are mostly wrong periods; use only stars marked as confirmed.

Licence: CC BY 4.0 for text, tables and code. The light curves belong to the OGLE project (please cite Soszynski et al. 2026, arXiv:2611.25024).
