# The orbit of OGLE-BLG-ECL-139622 does not shrink

This pair of stars was listed in 2017 with the fastest shrinking orbit of its survey (-1.943e-4 days per year). Data from 2001 to 2024 show a constant period of 2.8174323(3) days. Any steady change is below 4.3e-7 days per year. The old value can be explained by the way it was measured: one period per season, with a curve too smooth for short eclipses. The authors of 2017 had asked for new data themselves.

- `paper.pdf`: the note (preprint, not peer reviewed).
- `COLUMNS.md`: what the columns of the tables mean.
- `tables/`: times of the seasons, times from the symmetry of the eclipse, periods of single seasons, trials with 1 to 14 waves.
- `data/`: the Gaia DR4 measurements used, the seven points read from Figure 2 of the 2017 paper, and the numbers quoted from other sources.
- `code/`: `get_ogle.py` downloads the OGLE light curves, `measure.py` makes all numbers, tables and the figure, `make_paper.py` writes the numbers for the text, `check_numbers.py` checks every number in the text.

To repeat it: `python3 code/get_ogle.py && python3 code/measure.py && python3 code/make_paper.py && python3 code/check_numbers.py` (Python 3 with numpy and matplotlib, about one minute).

Licence: CC BY 4.0 for text, tables and code. The OGLE light curves belong to the OGLE project (please cite Soszynski et al. 2026, arXiv:2611.25024). Gaia data: ESA/Gaia/DPAC.
