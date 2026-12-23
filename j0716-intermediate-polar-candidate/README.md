# A steady 47.9-minute clock in an X-ray star: tables, light curves and programs

These files belong to `paper.pdf`: "A steady 47.9-minute clock in the X-ray source 1eRASS J071657.2-372826: an intermediate polar candidate" (A. Canli, 24 December 2026, preprint, not peer reviewed).

## In short

The star Gaia DR4 5589261737965864832 (07 16 57.27 -37 28 25.6, magnitude 18.0, about 500 parsecs away) gets brighter and fainter every 47.89907 minutes. The TESS satellite saw it in eight observing periods from 2019 to 2026, and one count of cycles fits all of them. A weaker period of 109.07 minutes is there too. The star also shines in X-rays.

Two clocks in one X-ray star are the mark of an intermediate polar: a white dwarf with a magnetic field that pulls matter from a companion and turns faster than the companion goes round it. This is the best reading, but it is **not proven**. The star is a candidate.

## What was known before

- Gaia DR4 already classes the star as a cataclysmic variable (a white dwarf fed by a companion), with probability 0.63.
- Gaia DR2 and DR4 list periods of 17.4 and 21.4 minutes for it. TESS shows neither.
- The X-ray source is in the ROSAT and eROSITA catalogues.

## What is not settled

- No spectrum and no X-ray pulse exist. An X-ray period of 47.90 minutes would prove the case.
- The second period may be the orbit, or the difference of the spin and the orbit. The paper lists five readings.
- The SIMBAD database did not answer while this was written, so we cannot say what it holds on the star. Other gaps are listed in the last section of the paper.

## For observers

`tables/maxima_2027.csv` has every predicted maximum of light from 1 January to 31 March 2027, with the height of the star in Chile, South Africa and Australia. `tables/nights_2027.csv` gives for each night and site the hours during which the star is well up. Four hours of fast photometry on a telescope of one metre show the clock; one spectrum shows whether matter falls in.

## Files

| place | content |
|---|---|
| `paper.pdf` | the paper |
| `data/` | the light curves of both programs, the measurements of Gaia, DECam, SkyMapper and NEOWISE, the neighbours |
| `tables/` | times of maximum, nights, the known accretors used for comparison |
| `results/` | the numbers that the programs wrote |
| `programs/` | the programs |
| `COLUMNS.md` | what every column means |

## Running the programs

Python 3 with numpy, scipy, astropy and matplotlib. Each one runs with plain `python programs/NAME.py` from this folder.

| program | what it does | internet |
|---|---|---|
| `check_numbers.py` | compares the numbers in the paper with the files | no |
| `a_curves.py`, `a_clock.py` | program A: light curves from the TESS pictures, then the period | first one yes (about 14 MB) |
| `b_stamps.py` | program B: cuts the TESS pictures out | yes (about 80 MB) |
| `b_clock.py`, `b_extra.py` | program B: ephemeris, test of the short periods, second period | no |
| `b_place.py` | which star it is (needs the cut-outs of `b_stamps.py`) | no |
| `b_gaia_periods.py` | looks for Gaia's two listed periods in TESS | no |
| `phase_other.py` | tests the clock in Gaia, DECam and SkyMapper data | no |
| `maxima_2027.py`, `make_tables.py`, `known_accretors.py`, `figures.py` | tables, comparison and figures | no |

Programs A and B share no code, but both were written with the same AI system (see the paper), so they are separate and not fully independent.

## Licence and sources

Creative Commons Attribution 4.0. The measurements come from TESS (MAST), Gaia DR4 (ESA/DPAC), eROSITA, ROSAT, DECam (NOIRLab Source Catalog DR2), SkyMapper DR4, NEOWISE and the catalogue of Ritter and Kolb; please also name these sources.
