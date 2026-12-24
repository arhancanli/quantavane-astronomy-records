# A candidate near little red dot hidden among Gaia's false redshift-5 quasars

Arhan Canli, Quantavane, 24 December 2026. Preprint, not peer reviewed. Start with `paper.pdf`.

## In plain words
Little red dots are compact red objects that the Webb telescope found in the young Universe. They may be black holes growing inside dense gas. Near ones are rare and valuable, because every telescope can study them.

- Gaia's quasar program mistakes the strong red hydrogen line of a near dot for the ultraviolet hydrogen line of a quasar at redshift 5. Three known near dots stand in its list with such false redshifts. We looked at the spectra of 341 objects from that list.
- **J234844.93+401210.1** (RA 357.18722, Dec +40.20283, G = 19.96, redshift 0.2149) has three public spectra from the Chinese telescope LAMOST, taken in 2016 and filed as a galaxy. They show a broad hydrogen line, no nitrogen line, and a dip on the blue side of the hydrogen line. Such dips are common in little red dots and very rare in other near active galaxies.
- It is a **candidate**, not a confirmed dot. Nobody has shown that it is blue in the ultraviolet, as dots are, and we found no X-ray observation deep enough to test it. A Seyfert galaxy behind dust remains possible.
- We picked it by a mark that we set after looking at the data. Our frozen rule had put it into the rest class, with 108 others, as a red active galaxy.
- **J051701.66-551228.7** (RA 79.25694, Dec -55.20797, G = 19.92) looks like a twin of the known near dot J1022+0841 in all colours. It has no sharp spectrum yet; its redshift of 0.19 comes from Gaia alone.
- `figures/finding_charts.pdf` shows where both are. The first is an evening target until mid-February 2027, the second is well placed from Chile until March.

Near dots were found before in SDSS and DESI by X. Lin, X. Ji, K. Park, W. Ding and their colleagues, and in several surveys, LAMOST among them, by contributors of the public register SkyDex. The paper names them.

## Files
- `paper.pdf`, `tex/`, `figures/`: the paper and its sources
- `tables/`: all numbers. `COLUMNS.md` explains every table. **`strong_halpha_114.csv` is a list of near objects with a very strong hydrogen line. Most of them are ordinary active galaxies behind dust, not dots.**
- `rules/`: the rule as frozen before the spectra were opened, with two addenda. In `RULE.sha256` the first hash belongs to the text above the first addendum, the second to the text with one addendum, the third to the whole file. `check_numbers.py` tests this. "Lane" means a working group of this project.
- `data/`: the LAMOST spectra, Gaia's spectra, infrared and optical light curves
- `programs/check_numbers.py`: compares the numbers of the text with the tables; needs only Python 3
- `programs/check/`: the programs for J2348+4012, written as a hostile check of the first ones. `lines.py`, `habs.py`, `more.py`, `skytest.py` need NumPy and SciPy; `colours.py` needs only Python 3
- `programs/figures.py`: figures and charts from `data/` and `tables/`
- `programs/search/`: the programs of the search as they were run; only paths were shortened. They read Gaia's bulk files page by page and ask public services, so they need the network, and `spec.py` needs the calibration files of GaiaXPy 3.0.0 (folder `calibrator_config/dr4` and the file `fluxCal_DIOPS-1620_BS_opt_800K_NoErrorCorrection.npz`), which are not included. `fit_halpha_first.py` is our first fit (it reads the original FITS files of LAMOST), replaced by `programs/check/`
- `logs/`: what the programs printed

## Data
ESA Gaia DR4; LAMOST DR8; Pan-STARRS1, SDSS, DES, VHS, UKIDSS, 2MASS, WISE and NEOWISE, ZTF, GALEX. Acknowledgements are in the paper.

Licence of our text, tables and programs: CC BY 4.0. The spectra and magnitudes of the surveys belong to them; please credit them. The work was done with the help of an AI system, as stated in the paper.
