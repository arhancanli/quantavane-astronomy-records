# Forecasts of the next eruption of T Coronae Borealis, scored before February 2027

Arhan Canli, Quantavane, 24 December 2026. Preprint, not peer reviewed. Start with `paper.pdf`.

## In plain words
T Coronae Borealis is a star that exploded in 1866 and 1946 and is expected to do so again. For a few days it should then be visible to the naked eye. Many papers have printed a date. We collected 55 such statements, 24 for this star and 31 for eleven others of its kind, and looked at how they came out.

- By 24 December 2026 no eruption had been reported.
- The dates printed before 2026 from the star's bright state, its fading in 2023 or its shifted light curve of 1946 have gone by. Only the year 2026 itself is left, for one more week. Forecasts built on the time between past eruptions are mostly open.
- Seven eruptions of such stars came after a forecast with a printed error. Two of them fell inside that error. The test we had fixed beforehand, whether printed errors are too small, ends undecided. Seven are few.
- From past eruptions alone, the chance that the star erupts by the end of 2027 is 9 to 14 per cent, and 38 to 47 per cent by the end of 2031. Other choices of data give 3 to 23 and 13 to 74.
- By that record the star is not overdue.
- Three printed windows lie between 24 January and the end of May 2027. Luck alone would put the eruption into one of them in 2 to 5 cases out of 100. So a hit would not prove a method, and a miss would change little.

A date that has gone by is a result, not a mistake. The authors took a risk by printing it, and only that makes a score possible.

The test was not blind: eruption dates are public. A first run used 38 statements. A separate critical check found gaps, and what was added or corrected afterwards is marked everywhere. Several sources we know only from their abstract, their title or a quotation; the table says which.

## Files
- `paper.pdf`, `tex/`, `figures/`: the paper and its sources
- `tables/forecasts.csv`: all 55 statements with the place in print, how we read the source, and what came of it
- `tables/finished.csv`, `tables/countings.csv`: the finished eruptions, and the five ways to count them
- `tables/chances.csv`, `tables/variations.csv`, `tables/windows_2027.csv`, `tables/silence.csv`: every chance in the paper, for each model
- `tables/COLUMNS.md`: what each column means
- `rule/`: the rule as frozen, its checksum, and all later changes with their dates. The rule uses the word "failed" as a technical mark, defined there; the paper does not use it.
- `programs/`: `check_numbers.py` (checks the numbers of the paper), `make_forecast_table.py`, `score.py`, `models.py`, `chances.py`, `bits.py`, `make_tables_tex.py`, `figures.py`
- `first_run/`: programs, second program, data and output of the first run
- `check/`: the programs of the critical check, written separately, and their output

Only folder names and a few labels were changed in the programs of `first_run/` and `check/` for this release. We ran them again afterwards. The output was the same, apart from the changed labels and the last digits of runs with random numbers.

## Run it
Checking the paper needs only Python 3:

    python programs/check_numbers.py

`programs/make_forecast_table.py`, `programs/score.py` and `programs/make_tables_tex.py` need nothing more either. The rest needs numpy, scipy and, for the figure, matplotlib, and takes about a minute in all:

    python programs/chances.py ; python programs/bits.py ; python programs/figures.py
    python first_run/code/tcrb_score.py scores      (also: table, orbit, check, controls)
    python first_run/second/tcrb_prog2.py scores    (also: table)
    python check/code/check_main.py score           (also: table, orbit, bits)

After the next eruption, put its date into the column `came` of `tables/forecasts.csv` and run `score.py` again.

## Earlier work
Chances for T CrB given its silence were printed before us by the public project https://github.com/exoplanet5/TCrB (15 December 2026), which also says that the star is not overdue, and by Pei et al. 2026 (doi:10.1093/mnras/stag1361).

## Licence
Paper and tables: CC BY 4.0. Programs: MIT. The dates belong to the papers named beside them; please cite those.

The work was done with the help of Claude (Anthropic), an AI system, under the author's direction.
