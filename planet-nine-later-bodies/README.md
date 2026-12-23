# Do distant bodies published since 2021 point to the side that was taken as evidence for Planet Nine?

Arhan Canli, Quantavane, 24 December 2026. Preprint, not peer reviewed. Start with `paper.pdf`.

## In plain words
Far beyond Neptune a few small bodies move on very wide orbits. In 2021, ten of the eleven then used had long axes pointing to one side of the sky. Brown and Batygin took this as evidence for an unseen ninth planet. We kept their direction as it was and looked only at the bodies published afterwards.

- Seven such bodies have been published since, with observations in at least two seasons. One of them points to the side of 2021. Chance alone gives one or two, a cluster as strong as in 2021 four or five.
- That speaks against so strong a cluster by about 10 to 1 (between 4 and 20). Other ways to describe where telescopes have looked give 5 to 60.
- Most of it hangs on one body, 2021 DK18. Without it the factor is 3.
- It does not rule out the planet. A weaker cluster is allowed, published models of a planet are not excluded, and all bodies together, old and new, decide nothing.
- About 24 later bodies in all are needed to decide at 10 to 1, about 100 at 100 to 1.
- The test was not blind: we had read the directions of four bodies before the rule was written. The main number was chosen after a critical check of our first version, which had given 115 to 1 and was too strong. The paper says why.

## For anyone who wants to continue
`tables/rubin_2026.csv` lists eight bodies found by the Rubin Observatory in early 2026, with the dates of their second seasons in 2027 and their directions now. A body whose orbit still has a semimajor axis of 150 to 1000 au and a perihelion above 42 au after the second season joins the test.

## Files
- `paper.pdf`, `tex/`, `figures/`: the paper and its sources
- `tables/bodies.csv`: all 28 bodies with elements, errors, epochs, dates of publication and sources
- `tables/rubin_2026.csv`: the eight Rubin bodies; `tables/factors.csv`: every variant of the main number
- `tables/COLUMNS.md`: what each column means
- `data/observations_three_bodies.csv`: positions of three bodies from public deposits, with their DOI
- `results/`: our orbits of these three, and the output for the seasons of 2027
- `programs/`: `check_numbers.py` (checks the numbers of the paper), `orbit_fit.py`, `second_season.py`, `reader_tables.py`, `make_tables_tex.py`, `figures.py`
- `first_and_second_program/`: the rule (`RULE.md`) with its hash, the first program (`code/main.py` and helpers), the second (`code/prog2.py`), data and output. The rule and the three hashed programs are unchanged since before the first run. They speak of eight new bodies; the paper explains why there are seven.
- `third_program/`: written separately for the critical check: `a.py` list of bodies and dates, `b.py` main numbers, `c.py` rule of 2021, strays, pictures of planets, number of bodies needed, `d.py` test of 2021 and search effort, `e.py` numbers for the seven, `vm35.py` orbit of 2018 VM35 as public in 2020, `seven.py` everything quoted for the seven and the ten

## Run it
Checking the paper needs only Python 3:

    python programs/check_numbers.py

The rest needs numpy, scipy, astropy and matplotlib, and under 1 GB of memory. Run in this order, each from the folder named:

    here:                      python programs/orbit_fit.py
    in third_program:          python code/a.py ; python code/b.py ; python code/c.py ; python code/d.py ; python code/e.py ; python code/seven.py
    here:                      python programs/second_season.py ; python programs/reader_tables.py ; python programs/make_tables_tex.py ; python programs/figures.py
    in first_and_second_program: python code/controls.py ; python code/main.py sim ; python code/main.py real ; python code/prog2.py a

`c.py` and one part of `seven.py` need two pages of published papers as pictures (made with `pdfpage.swift`; the head of `seven.py` says which). They are not ours to give away and are not included.

## Sources and licence
Orbits: Small-Body Database and Horizons, Jet Propulsion Laboratory (https://ssd.jpl.nasa.gov). Dates and positions: Minor Planet Center of the International Astronomical Union. Positions of 2026 BT17, 2026 DE92 and 2026 HZ21: doi:10.5281/zenodo.25167264 and doi:10.5281/zenodo.25542628 (D. Jimenez Alba), doi:10.5281/zenodo.25186572 (A. W. Doos), all CC BY 4.0. Paper and tables: CC BY 4.0. Programs: MIT.

The work was done with the help of Claude (Anthropic), an AI system, under the author's direction.
