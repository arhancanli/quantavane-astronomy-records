# TIC 155083892: a candidate transiting brown dwarf

A bright star (G = 11.0) in the southern sky is crossed every 5.97 days by a dark body as large as Jupiter. Velocities of the star in Gaia DR4 show that this body is heavy: about 58 Jupiter masses (68 percent range 51 to 66). That is a brown dwarf, an object between planets and stars. It is a **candidate**: no spectrum was taken for this note, the Gaia velocities scatter more than they should, and an unseen third star could make the body a very small star instead.

Who found what
- The dips were first listed by the automatic search of IJspeert et al. (2024, A&A 691, A242).
- Z. Simon found them independently, gave the exact clock and proposed a planet or substellar body (December 2026, doi:10.5281/zenodo.25401874 and 10.5281/zenodo.25424238).
- The orbit is from Gaia DR4 (ESA). This note only puts the two together.

What is here
- `paper.pdf`: the note, four pages. `tex/`: its source.
- `tables/light_curve.csv`: TESS light curve, 10 minute means (30 in sector 2), from the public TESS-SPOC files (sectors 2, 29, 69) and the QLP file (sector 96).
- `tables/gaia_velocities.csv`: the 35 single velocities of Gaia DR4 (table of single-epoch RVS parameters), times as BJD - 2457000.
- `tables/dips.csv`: time and depth of each of the 14 dips. `tables/checks.csv`: every test with its number.
- `tables/posterior_summary.csv`: results of the fits; `tables/posterior_*.csv`: 4,000 draws of each fit (first line = best fit).
- `tables/hidden_light.csv`: what the body would be if a third star gave part of the light. The first row (no hidden light) gives 65 Jupiter masses, not 58, because this calculation uses the single best fit and not the middle of all allowed fits.
- `tables/dates_2027.csv`: transits and velocity extremes, 1 January to 30 June 2027, with errors.
- `tables/velocity_scatter_other_stars.csv`: scatter of the Gaia velocities of 29 other stars, for comparison.
- `programs/`: the programs, in the order given in `README_programs.txt`.

How to check
- `python programs/check_numbers.py` compares the numbers of the paper with the tables. It needs nothing but Python.
- `python programs/bd_fit.py ecc` repeats the main fit (numpy, about 10 minutes). `python programs/bd_checks.py` repeats the tests.

Licence: CC BY 4.0 for text, tables and programs. The data belong to ESA/Gaia/DPAC and NASA/TESS; please cite them too. Preprint, not peer reviewed.

The work was done with the help of Claude (Anthropic), an AI system, under the author's direction. Arhan Canli, Quantavane, 24 December 2026.
