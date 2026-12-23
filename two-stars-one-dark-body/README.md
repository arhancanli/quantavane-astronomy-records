# A brown dwarf candidate that circles two stars: tables and programs

These files belong to `paper.pdf`: "A brown dwarf candidate that circles two stars in Gaia DR4, and a second dark candidate with an open period" (A. Canli, 24 December 2026, preprint, not peer reviewed).

## In short

- **Gaia DR4 1990304238868416256** is a pair of small stars circling each other every 30 days. A dark body of about 26 Jupiter masses (23 to 28), a brown dwarf candidate, circles both every 684 days. Gaia's own mass table already lists it at 22 Jupiter masses, computed as if there were one star. No velocity measurement has confirmed it yet.
- **Gaia DR4 743703484570197760**, on Gaia's list of planet candidates as ASOI-07791, is a pair of stars circling every 7.6 days. We find that a dark body of 11 to 24 Jupiter masses goes around both, in an orbit longer than about 1,500 days. Whether it is a heavy planet or a light brown dwarf is open.

Both outer orbits were published by Gaia on 2 December 2026. What is added here: positions and velocities fitted together, masses that count both stars, tests against a hidden third star, and the dates on which one or two spectra can decide.

## What is not settled

- The slow swing of the pair around the dark body has not been seen in velocities. Gaia measures 0.04 +- 0.35 km/s where 0.58 is expected for the first star.
- That the bodies are dark is shown indirectly, by velocities, brightness, the mean spectrum and artificial triples.
- The test on which our first program relied (the size of the inner orbit) proves nothing here, because the lines of two stars melt together in Gaia's spectrograph. The paper explains it.
- The period of the second body has no upper end.
- No statement on how common such bodies are can be made from this work.

## For observers

`tables/velocity_extremes.csv` lists the dates in 2027 and 2028 on which the inner pair reaches its highest and lowest velocity. One or two spectra near those dates, at a resolution of 50,000 or more, show whether a second bright star is there. `tables/expected_velocities_*.csv` give the expected velocity of the pair and of the slow orbit. The sign of the slow orbit may be reversed.

## Files

| place | content |
|---|---|
| `paper.pdf` | the paper |
| `tables/` | tables for readers; every column is explained in `tables/COLUMNS.md` |
| `data/` | the Gaia positions, velocities and spectra used, the rows of the Gaia tables with ESA's column descriptions, comparison stars |
| `programs/` | both programs, the tests, the figures and the check of all numbers |
| `results/` | what the programs wrote |
| `tex/` | source of the paper and figures |

## How to run

Python 3 with numpy, scipy and matplotlib. Every program is started with plain `python file.py` in the folder `programs`; each takes from seconds to a few minutes on one processor and little memory. Order:

```
python first_program.py
python second_program_fit.py 1990304238868416256
python second_program_fit.py 743703484570197760
python dark_brightness.py
python observing_dates.py
python dark_spectra.py 1990304238868416256
python dark_spectra.py 743703484570197760
python dark_triples.py 1990304238868416256
python dark_triples.py 743703484570197760
python false_alarms.py 1990304238868416256
python false_alarms.py 743703484570197760
python reader_tables.py
python figures.py
python make_paper.py
python check_numbers.py
```

`check_numbers.py` can be started alone. It compares every number of the text with the files and lists where the other numbers come from.

The first program fits positions only. The second was written separately and fits positions and velocities together. Both read the same Gaia data. The programs were tidied up for this release and run again; all numbers of the paper come from that run. The search from which the two stars come is not included.

## Magnitudes

All magnitudes are catalogue means (`gaia_source`, 2MASS, AllWISE). No epoch fluxes were turned into magnitudes. The mean G fluxes agree with the DR4 zero point 25.6237.

## Sources and licence

Gaia DR4 and DR3 (ESA/Gaia/DPAC), 2MASS, AllWISE. Tables and text: CC BY 4.0. Programs: MIT licence. The analysis and the draft of the text were made with the help of Claude (Anthropic), an AI system, under the author's direction. Contact: arhan@quantavane.com
